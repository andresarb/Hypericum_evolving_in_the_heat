#* Runs all analysis scripts in order (01 to 12), from the project root.
#* Scripts 09 and 10 reuse the saved selection gradients in outputs/models if
#* they are there, so the full run is quick. Without them it takes a few hours.
#* If you need to re-run them set rerun_gradients <- TRUE in scripts 09 and 10.
scripts <- list.files("scripts", pattern = "^(0[1-9]|1[0-9])_.*\\.R$", full.names = TRUE)
invisible(lapply(scripts, function(f) {
  message("Running ", f)
  source(f)
}))

#* Saves the R and package versions used
writeLines(capture.output(sessionInfo()), "outputs/sessionInfo.txt")
