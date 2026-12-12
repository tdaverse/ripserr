.Deprecated(msg = paste(
  "'data(\"aegypti\")' is deprecated;",
  "use 'data(\"aegypti_prediction\")' instead,",
  "which loads both 'aegypti' and 'case_predictors'."
))

.path <- system.file("data", "aegypti_prediction.rda", package = "ripserr")
if (!nzchar(.path)) {
  .path <- file.path("data", "aegypti_prediction.rda")
}
load(.path, envir = environment())
rm(.path)
