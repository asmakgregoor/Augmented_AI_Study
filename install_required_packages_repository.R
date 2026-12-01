##Install packages##

.libPaths(c("REDACTED", .libPaths())) #Set folder to own preferred setting

required_packages <- c( "dplyr",  "corrplot",
                       "ROCR", "rjson", "PropCIs", "ggplot2", "gridExtra", "cowplot",
                       "grid",  "caret", "networkD3", "htmltools", "irr") #"xlsx", "data.table","gt", "patchwork", "lubridate",

for(package in required_packages) {
  if(!require(package, character.only = TRUE)) install.packages(package)
  library(package, character.only = TRUE)
}

