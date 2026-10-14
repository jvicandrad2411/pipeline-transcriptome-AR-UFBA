## Runs the whole pipeline from the repository root:  Rscript run_all.R
for (s in c("01_preprocessing", "02_descriptive_analyses", "03_feature_selection",
            "04_ml_arena_reduction", "05_external_preprocessing", "06_external_validation"))
  local({ cat("\n===========", s, "===========\n"); source(file.path("R", paste0(s, ".R")), local = TRUE) })
