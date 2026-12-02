# First-year outcomes; row types distinguish functional outcomes from structural findings.
annual_outcome_dictionary <- data.frame(
  outcome = c("aphakia_pseudophakia", "phthisis", "corneal_scar", "iris_defect_synechiae",
              "erm", "retinal_scar", "interocular_va_difference"),
  outcome_label = c("Aphakia or pseudophakia (lens status)", "Phthisis bulbi",
                    "Corneal scar or leukoma", "Iris defect or synechiae", "Epiretinal membrane",
                    "Retinal atrophy or scar", "Lower VA than the fellow eye (≥2 lines)"),
  outcome_type = c("Lens status", rep("Structural finding", 5), "Functional outcome"),
  stringsAsFactors = FALSE
)
