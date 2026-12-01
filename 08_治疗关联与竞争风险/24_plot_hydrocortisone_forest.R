local({
  suppressPackageStartupMessages({
    library(data.table)
    library(ggplot2)
    library(patchwork)
  })
  folder <- "修改_1/R1-M1_新版液体激素Cox/敏感性分析/04_氢化可的松"
  d <- fread(file.path(folder, "results/Hydrocortisone_Cox_effects.csv"))
  stopifnot(identical(d$group, c("C1+C5+C6", "C2+C3+C4")))
  format_p <- function(p) ifelse(p < .001, "<0.001", sprintf("%.3f", p))
  d[, `:=`(row = .N:1L, group = gsub("+", " + ", group, fixed = TRUE),
           hr_text = sprintf("%.2f (%.2f–%.2f)", HR, lower, upper), p_text = format_p(p))]
  limits <- c(min(.25, .89 * min(d$lower)), max(3, 1.12 * max(d$upper)))
  breaks <- c(.125, .25, .5, 1, 2, 3, 4, 6, 8)
  breaks <- breaks[breaks >= limits[1] & breaks <= limits[2]]

  theme_base <- theme_classic(base_size = 12, base_family = "sans") +
    theme(plot.title.position = "plot", axis.text = element_text(colour = "black"))
  text_column <- function(data, field, heading, yrange) {
    ggplot(data, aes(x = 0, y = row, label = .data[[field]])) +
      geom_text(hjust = 0, size = 3.65, colour = "black") +
      scale_y_continuous(limits = yrange, expand = c(0, 0)) +
      scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
      coord_cartesian(clip = "off") + labs(title = heading) +
      theme_void(base_family = "sans") +
      theme(plot.title = element_text(size = 12, face = "plain", colour = "black", margin = margin(b = 7)),
            plot.margin = margin(7, 0, 7, 3))
  }
  forest <- function(data, title, color, column_title) {
    yrange <- c(.5, nrow(data) + .5)
    chart <- ggplot(data, aes(y = row)) +
      geom_hline(yintercept = data$row, colour = "grey93", linewidth = .4) +
      geom_vline(xintercept = 1, linetype = "dashed", colour = "grey45", linewidth = .5) +
      geom_errorbar(aes(xmin = lower, xmax = upper), orientation = "y", width = .14,
                    colour = color, linewidth = .85) +
      geom_point(aes(x = HR), colour = color, size = 3) +
      scale_x_log10(limits = limits, breaks = breaks, labels = scales::label_number()) +
      scale_y_continuous(limits = yrange, expand = c(0, 0)) +
      labs(title = "ICU mortality", x = "Hazard ratio", y = NULL) + theme_base +
      theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), axis.line.y = element_blank(),
            plot.title = element_text(size = 12, margin = margin(b = 7)), plot.margin = margin(7, 8, 7, 2))
    wrap_plots(text_column(data, "group", column_title, yrange), chart,
               text_column(data, "hr_text", "HR (95% CI)", yrange),
               text_column(data, "p_text", "p", yrange),
               nrow = 1, widths = c(2.15, 3.2, 1.75, .6)) +
      plot_annotation(title = title, theme = theme(
        plot.title = element_text(size = 16, colour = "#172B37", face = "plain"),
        plot.margin = margin(10, 15, 10, 15)))
  }

  figure <- forest(d, "Intravenous hydrocortisone and ICU mortality", "#285F82", "Trajectory group")
  target <- file.path(folder, "figures/Hydrocortisone_ICU_mortality_Cox")
  pdf_output <- tempfile(fileext = ".pdf")
  on.exit(unlink(pdf_output))
  grDevices::quartz(file = pdf_output, type = "pdf", width = 11.8, height = 2.9, bg = "white")
  tryCatch(print(figure), finally = grDevices::dev.off())
  stopifnot(file.exists(pdf_output), file.size(pdf_output) > 0,
            file.copy(pdf_output, paste0(target, ".pdf"), overwrite = TRUE))
  ggsave(paste0(target, ".jpg"), figure, width = 11.8, height = 2.9, dpi = 300,
         device = ragg::agg_jpeg, quality = 95, bg = "white")
  ggsave(paste0(target, ".tiff"), figure, width = 11.8, height = 2.9, dpi = 300,
         device = ragg::agg_tiff, compression = "lzw", bg = "white")
  cat("Hydrocortisone forest plot saved in PDF, JPG and TIFF.\n")
})
