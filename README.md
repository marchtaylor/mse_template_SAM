# mse_template_SAM

```         
library(icesTAF)
## icesTAF::clean()  # Remove working directories (force re-install everything).
taf.bootstrap(clean = TRUE)
sourceAll()
```

## Structure of the code

Four main scripts are used: data.R, model.R, output.R, and report.R. In most cases, these scripts source other sub-scripts in a defined sequence. The script hierarchy and a brief description of each script is as follows:

- **data.R**
  - **data_01_objects.R** - Creates FLStock from SAM fit (stockassessment package). Calls config.R, which contains settings.
- **model.R**
  - **model_01_propagate_stock.R** - Uses information on the SAM estimated process residuals and historical uncertainty to generate starting FLStocks for each iteration
  - **model_02_srr_fits.R** - Fits segmented regression to each of the starting FLStock realizations (from **model_01**), with fixed breakpoint at each iterations unique **empirical Blim**.
  - **model_03_condition_mse** - Condition objects for use in mse projection.
  - **model_04_run_mse** - Runs 3 scenarios:
    - Fscan with assessment error, and without harvest control rule (HCR) to determine MSY reference points (Fmsy, FmsyUpper, FmsyLower, Bmsy, etc.)
    - Single projection without assessment error, without HCR, and at Ftarget equal to Fmsy, to determine Fmsy Btrigger
    - Fscan with assessment error, and with HCR to determine precautionary reference point, Fpa.
- **output.R**
  - **output_01_refpts_summary.R** - Produces summary figures of Fscans: 1. landings & SSB, 2. risk probability.
- **report.R** - To generate final report with Rmarkdown.
  - **report_01_srr_prod.Rmd** - generates other figures and tables.
