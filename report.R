# Produce plots and tables for report

# Before:
# After:

library(icesTAF)

mkdir("report")

load(file = "model/settings.Rdata", verbose = F)
mkdir(file.path("report", scenName))


rmarkdown::render(
  input="report_01_srr_prod.Rmd",
  output_file = file.path("report", "report_01_srr_prod.html")
)

# rmarkdown::render(
#   input="report_02_refpt_compare.Rmd",
#   output_file = file.path("report", scenName, "report_02_refpt_compare.html")
# )

rmarkdown::render(
  input="report_03_refpt_WD.Rmd",
  output_file = file.path("report", scenName, "pok.27.3a46_refpts_WD.docx")
)

