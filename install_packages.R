packages <- c("readxl", "dplyr", "tidyr", "ggplot2", "lme4", "nlme", "geepack", "mitml", "pan")
missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly=TRUE)]
if(length(missing)) install.packages(missing, repos="https://cloud.r-project.org")
