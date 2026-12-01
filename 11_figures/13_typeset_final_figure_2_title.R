stopifnot(Sys.getenv("RSTUDIO") == "1")
source("修改_1/V15图件更新_20261128/scripts/common.R", local = TRUE)
root <- "修改_1/V16_Fig2_标题_20261201"
stage <- file.path(root, "staging")

eval(parse(text = block("Manuscript_results_20261029/scripts/plot_figure4_OR.R",
                        "title4<-", "p4<-")))
eval(parse(text = block("修改_1/V15_Fig2_Fig3与S4D_20261128/scripts/trajectory.R",
                        "pred <-", "export(g2")))

panel <- ggplotGrob(g2)
title_cell <- which(panel$layout$name == "title")
stopifnot(length(title_cell) == 1L, length(panel$grobs[[title_cell]]$children) == 1L)
panel$grobs[[title_cell]]$children[[1L]]$gp <- title4$gp

export(panel, "Figure_02_trajectories_support", 16, 8.4, main = TRUE)
cat("V16 Figure 2 exported successfully.\n")
