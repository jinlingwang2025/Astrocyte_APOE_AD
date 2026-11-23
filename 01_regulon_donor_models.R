# Refit donor-level quasi-binomial models from the retained donor x regulon tables.
# Source: 5_regions_integraion_SCENIC.ipynb, cells 8, 47, 77, 144, 174 (one-based).
# Selection precedes hypothesis testing: union of state RSS top20 and APOE-hi RSS top20.
# Existing donor tables retain state_n >= 5. BH correction is within region over
# all candidate regulons, never over only the significant or displayed subset.
files <- c(EC = "EC_astH0_union33_donor_regulon_AUC_APOEhi.rds",
           TC = "TC_astH0_union31_donor_regulon_AUC_APOEhi.rds",
           MTC = "MTC_astH0_union_donor_regulon_AUC_APOEhi.rds",
           HIP = "HIP_astH0_union_donor_regulon_AUC_APOEhi.rds",
           PFC = "PFC_astH0_union39_donor_regulon_AUC_APOEhi.rds")
all_results <- list()
for (region in region_order) {
  donor_data <- readRDS(scenic_path(region, files[[region]]))
  required <- c("individual_ID", "regulon", "state_n", "APOE_hi_n", "mean_AUC")
  stopifnot(all(required %in% names(donor_data)), all(donor_data$state_n >= 5),
            !anyDuplicated(donor_data[c("individual_ID", "regulon")]))
  results <- do.call(rbind, lapply(unique(donor_data$regulon), function(regulon) {
    d <- donor_data[donor_data$regulon == regulon, ]
    d$AUC_z <- as.numeric(scale(d$mean_AUC))
    fit <- glm(cbind(APOE_hi_n, state_n - APOE_hi_n) ~ AUC_z,
               family = quasibinomial(link = "logit"), data = d)
    coef_table <- summary(fit)$coefficients
    data.frame(regulon = regulon, donor_n = nrow(d),
               coefficient = coef_table["AUC_z", "Estimate"],
               OR = exp(coef(fit)["AUC_z"]),
               p_value = coef_table["AUC_z", "Pr(>|t|)"])
  }))
  rownames(results) <- NULL
  results$FDR <- p.adjust(results$p_value, method = "BH")
  results <- results[order(results$FDR), ]
  results$Region <- region
  all_results[[region]] <- results
  write_table(results, paste0(region, "_regulon_donor_refit"))
  saved <- readRDS(scenic_path(region, paste0(region, "_astH0_union_results.rds")))
  saved <- saved[match(results$regulon, saved$regulon), ]
  delta <- vapply(c("coefficient", "p_value", "FDR"), function(column) {
    if (anyNA(saved[[column]]) || anyNA(results[[column]])) return(Inf)
    max(abs(results[[column]] - saved[[column]]))
  }, numeric(1))
  comparison <- data.frame(Region = region, quantity = names(delta), max_absolute_difference = unname(delta))
  write_table(comparison, paste0(region, "_regulon_donor_validation"))
  if (any(delta > 1e-8)) warning(region, ": refitted donor results differ from the saved manuscript checkpoint.")
}
saveRDS(all_results, result_path("results/regulon_donor_refits.rds"))
