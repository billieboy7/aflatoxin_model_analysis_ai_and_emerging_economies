# Follow these instructions first:
# 1. Clone/download the authors' repository:
#    https://github.com/wstafstrom/kongwa_mycotoxin_modeling
# 2. Put this script in the repository root, or setwd() to that directory.
#
# Fastest exact-replication route:
# use the authors' saved R workspace, which contains the processed model table.

required <- c("lme4", "lmerTest", "MuMIn")

for (pkg in required) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
}

library(lme4)
library(lmerTest)
library(MuMIn)

# Load the authors' saved processed workspace.
load("kongwa_mycotoxin.RData")

# Confirm the model-ready object exists.
stopifnot(exists("all_preds_maizemask_mill"))

aflatoxin_2019_model <- lmer(
  af_log10ppb ~
    savgol_snv_PC1 + savgol_snv_PC2 + savgol_snv_PC3 +
    savgol_snv_PC4 + savgol_snv_PC5 +
    ndvi_dekad_PC1 + ndvi_dekad_PC2 + ndvi_dekad_PC3 +
    soil_PC1 + soil_PC2 + soil_PC3 + soil_PC4 + soil_PC5 +
    (1 | mill_village),
  data = all_preds_maizemask_mill,
  REML = TRUE
)

cat("\n===== MODEL SUMMARY =====\n")
print(summary(aflatoxin_2019_model))

cat("\n===== MARGINAL / CONDITIONAL R2 =====\n")
print(MuMIn::r.squaredGLMM(aflatoxin_2019_model))

cat("\n===== DATA CHECK =====\n")
cat("Observations:", nobs(aflatoxin_2019_model), "\n")
cat("Village groups:",
    length(unique(model.frame(aflatoxin_2019_model)$mill_village)),
    "\n")


saveRDS(aflatoxin_2019_model, file = "aflatoxin_2019_model.rds")
