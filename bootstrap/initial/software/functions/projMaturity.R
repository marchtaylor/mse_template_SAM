#' Generate future stock maturity at age
#' 
#' @description
#' Generate future stock maturity at age as specified by a model 
#'   predicting next year's maturity using previous maturity and (optional) year 
#'   effects. Output is an FLQuant object with
#' 
#'
#' @param stock FLStock object
#' @param matMod Linear model fit using initial stock maturity (`m`) to predict 
#'   next age weight (`m2`), with optional year effect (`year`). Both `m` and 
#'   `m2` are logit transformed; e.g.: 
#'   `gam(qlogis(m2) ~ s(qlogis(m)) + s(year)...`.
#' @param dy numeric. First data year to use in the projections. Will take any 
#'   existing data from the input FLStock object, and predict all future values. 
#'   first year in the output, and will use any existing 
#' @param fy numeric. Final year to use in the projections.
#' @param niter numeric. Number of iterations to simulate
#' @param yearSamp numeric vector. Vector of data year values to resample for 
#'  random year effects in projections 
#' @param recSamp numeric vector. Vector of data year values to resample for
#'  initial cohort maturity at recruitment age.
#' @param pgExpand numeric. Number of years to expand the plusgroup ages for 
#'   projected maturity. These projected values Will later be collapsed to a 
#'   single plusgroup weight according to a weighted mean, assuming decreasing 
#'   numbers at age according to a provided total mortality value (`Zterminal`)
#' @param Zterminal numeric. Total mortality values assumed for collapsing 
#'   plusgroup into a single weighted mean value.
#'
#' @returns FLQuant
#' @export
#' 
#' 
#' 
projMaturity <- function(stock, matMod, dy, fy, niter = 20, 
  yearSamp = c((dy-5):(dy-1)), recSamp = yearSamp+1, pgExpand = 5, Zterminal = 0.6){

  minage <- range(stock)["min"]
  maxage <- range(stock)["max"]
  maxagePlus <- maxage + pgExpand
  CV <- sd(matMod$residuals)
  
  flq <- stock@mat
  flqExt <- window(flq, start = dy, end = fy)
  flqExt <- propagate(flqExt, iter = niter)
  df <- tibble(as.data.frame(FLCohort(flqExt)))
  
  # remove redundant dims
  tmp <- apply(df, 2, FUN = function(x){length(unique(x))})
  df <- df |> select(-which(tmp==1))
  
  # extend plusgroup
  df <- df |> full_join(
    expand_grid(age = maxage + seq(pgExpand), cohort = unique(df$cohort), iter = unique(df$iter), data = NaN)
  )
  
  # rename and add year effects (same year effect used across ages of a given iteration)
  df <- df |> mutate(year = cohort + age)
  df <- df |> arrange(iter, cohort, age)
  df <- df |> rename(m = data, yearOrig = year)
  df <- df |> mutate(iter = an(ac(iter)))
  
  lut <- expand_grid(iter = sort(unique(df$iter)), yearOrig = sort(unique(df$yearOrig)))
  lut <- lut |> mutate(year = sample(yearSamp, size = nrow(lut), replace = TRUE))
  df <- df |> left_join(lut, by = join_by(iter, yearOrig))
  
  # prediction 
  dfp <- df
  
  # sample initial weight if minage is.na
  hit <- is.na(dfp$m) & dfp$age == minage
  
  dfp$m[hit] <- sample(
    c(flq[ac(minage), ac(recSamp)]),
    size = sum(hit),
    replace = TRUE
  )
  
  for(a in minage:(maxagePlus-1)){
    dfpa <- dfp |> filter(age == a)
    
    # prediction with error added
    dfpa$m2 <- plogis(predict(matMod, newdata = dfpa) + rnorm(n = nrow(dfpa), mean = 0, sd = CV))
    dfpa <- dfpa |> mutate(age2 = a + 1)
    
    dfpa2 <- dfpa |> select(age2, cohort, iter, m2)
    dfpa2 <- dfpa2 |> rename(age = age2, m = m2)
    
    dfp <- dfp |> rows_patch(dfpa2, by = c("age", "cohort", "iter"), unmatched = "ignore")
  }
  
  # collapse plusgroup ages with weighted mean
  dfp1 <- dfp |> filter(age < maxage)
  dfp2 <- dfp |> filter(age >= maxage)
  
  dfp2 <- dfp2 |> mutate(n = exp(-Zterminal*(age-maxage)))
  dfp2 <- dfp2 |> group_by(cohort, iter) |> 
    summarise(age = maxage, m = weighted.mean(x = m, w = n), yearOrig = min(yearOrig)) |> 
    ungroup()
  
  dfp1 <- dfp1 |> select(age, yearOrig, iter, m)
  dfp2 <- dfp2 |> select(age, yearOrig, iter, m)
  
  dfp <- bind_rows(dfp1, dfp2)
  
  dfp <- dfp |> rename(year = yearOrig, data = m)
  
  dfp <- dfp |> filter(year > dy, year <= fy)
  dfp <- dfp |> arrange(iter, year, age) # important before passing to as.FLQuant
  flqp <- as.FLQuant(dfp)

  return(flqp)
}

