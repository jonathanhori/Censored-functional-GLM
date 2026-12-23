# Run all reported simulation settings in separate R processes.

script_path <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (length(script_path)) {
  root <- dirname(normalizePath(sub("^--file=", "", script_path[[1]])))
} else {
  root <- normalizePath(getwd())
}

scripts <- c(
  "01_setting1_one_functional.R",
  "02_setting2_three_functional.R",
  "03_setting3_p5.R",
  "04_setting3_p2_sensitivity.R"
)
rscript <- file.path(R.home("bin"), "Rscript")

for (script in scripts) {
  cat("\n=== Running", script, "===\n")
  status <- system2(rscript, file.path(root, script))
  if (!identical(status, 0L)) {
    stop(script, " exited with status ", status)
  }
}

output_dir <- file.path(root, "outputs")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
writeLines(capture.output(sessionInfo()), file.path(output_dir, "session_info.txt"))
cat("\nAll simulation settings completed.\n")
