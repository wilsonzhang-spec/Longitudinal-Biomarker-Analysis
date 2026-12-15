# Run from repository root: Rscript run.R
packages <- c("readxl", "dplyr", "tidyr", "ggplot2", "lme4", "nlme", "geepack", "mitml", "pan")
missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly=TRUE)]
if(length(missing)) stop("Install required packages: ", paste(missing, collapse=", "))
data <- as.data.frame(readxl::read_excel("Synthetic_Longitudinal_43_Variables.xlsx", sheet="Synthetic_Data"))
stopifnot(ncol(data)==43L, all(grepl("^SIM", data$ID)))
data6 <- data
source("01_exploration.R")
source("02_longitudinal_models.R")
source("03_export.R")
