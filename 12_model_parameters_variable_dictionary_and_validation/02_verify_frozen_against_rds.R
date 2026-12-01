args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L)
package_dir <- args[1L]
data_dir <- "修改_1/R1-M2_三库统一有效在药窗_LCMM"
read_model <- function(db) {
  readRDS(file.path(data_dir, "V8对齐图表/private",
                    paste0(db, "_Figure7_recalibration_only.rds")))
}
model <- readRDS(file.path(data_dir, "private/MIMIC-IV_selected_model.rds"))
vectors <- list(frozen = model$fit$best, eicu = read_model("eICU")$best,
                hirid = read_model("HiRID")$best)
stopifnot(identical(model$display_mapping, c(2L, 4L, 6L, 1L, 5L, 3L)),
          identical(unname(vectors$frozen[12:25]), unname(vectors$eicu[12:25])),
          identical(unname(vectors$frozen[12:25]), unname(vectors$hirid[12:25])))
params <- file.path(package_dir, "12_model_parameters_variable_dictionary_and_validation/03_v16_frozen_layer2_parameters.csv")
x <- read.csv(params)
for (k in names(vectors)) {
  stopifnot(length(vectors[[k]]) == 25L, max(abs(x[[k]] - vectors[[k]])) < 1e-12)
}
source(file.path(package_dir, "12_model_parameters_variable_dictionary_and_validation/01_frozen_lcmm.R"))
example <- data.frame(id = rep(c("test_A", "test_B"), each = 12L), t = rep(1:12, 2L),
                      y = c(seq(1, .1, length.out = 12L), seq(.5, 1.8, length.out = 12L)))
pr <- predict_frozen_lcmm(example, read_lcmm_parameters(params))
stopifnot(nrow(pr) == 2L, max(abs(rowSums(pr[3:8]) - 1)) < 1e-12)
cat("Table S15A: 75 values match the 3 fit objects; positions 12-25 fixed; posterior test passed.\n")
