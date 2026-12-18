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
  - **model_01_propagate_stock.R** - Uses information on the SAM estimated process residuals and historical uncertainty to generate starting FLStocks for each iteration.
  - **model_02_srr_fits.R** - Fits segmented regression to each of the starting FLStock realizations (from **model_01**), with fixed breakpoint at each iterations unique **empirical Blim**.
  - **model_03_condition_mse** - Condition objects for use in mse projection.
  - **model_04_run_mse** - Runs 3 scenarios:
    - Fscan with assessment error, and without harvest control rule (HCR) to determine MSY reference points (Fmsy, FmsyUpper, FmsyLower, Bmsy, etc.).
    - Single projection without assessment error, without HCR, and at Ftarget equal to Fmsy, to determine Fmsy Btrigger.
    - Fscan with assessment error, and with HCR to determine precautionary reference point, Fpa.
  - **model_05_rebuild_condition_mse** (optional) - Conditions objects for use in rebuilding mse projection. Conditioning generally similar to the regular mse (model_03), but takes into account a different projection period (see model_06).
  - **model_06_rebuild_condition_mse** (optional) - Runs rebuilding scenarios for different defined HCRs (currently F=0 and ICESHCR). A sequence of F values is used to fish down the stock to various equilibrium starting points, followed by a recovery period using the HCR.
- **output.R**
  - **output_01_refpts_summary.R** - Produces summary figures of Fscans: 1. landings & SSB, 2. risk probability.
  - **output_02_rebuild_summary.R** - Produces summary figure of rebuilding for each tested HCR. Rebuilding time (Trebuild) of plotted against initial equilibrium SSB.
- **report.R** - To generate final report with Rmarkdown. Currently empty.
