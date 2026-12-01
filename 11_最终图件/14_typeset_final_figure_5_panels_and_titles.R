stopifnot(Sys.getenv("RSTUDIO") == "1")
source("修改_1/V15图件更新_20261128/scripts/common.R", local = TRUE)
root <- "修改_1/V16_Fig5_面板与标题_20261201"
stage <- file.path(root, "staging")

# Reuse the title style from the source of the V16 Figure 4.
eval(parse(text = block("Manuscript_results_20261029/scripts/plot_figure4_OR.R",
                        "title4<-", "p4<-")))

# Load the same alluvial renderer and aggregate counts used for V16 Figure 5.
layout_path <- "修改_1/V15图件更新_20261128/scripts/main_layout.R"
eval(parse(text = block(layout_path, "m5 <-", "export(arrangeGrob(support")))

panel_title <- function(panel, tag) {
  title_cell <- which(panel$layout$name == "title")
  stopifnot(length(title_cell) == 1L, length(panel$grobs[[title_cell]]$children) == 1L)
  title <- panel$grobs[[title_cell]]$children[[1L]]
  title$label <- paste0(tag, "  ", title$label)
  title$gp <- title4$gp
  panel$grobs[[title_cell]]$children[[1L]] <- title
  panel
}

left <- panel_title(support("icu_death", "icu_deaths", "ICU outcome"), "A")
right <- panel_title(support("hosp_death", "hospital_deaths", "hospital outcome"), "B")
export(arrangeGrob(left, right, ncol = 2), "Figure_05_support_intensity",
       24, 8.5, main = TRUE, dpi = 600)
cat("V16 Figure 5 exported successfully.\n")
