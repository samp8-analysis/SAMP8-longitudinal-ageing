# Figures for within-mouse regression and sensitivity analyses.
library(ggplot2)
library(patchwork)

# Preserve the original mouse palette and symbols when the original IDs are used.
mouse_colours <- c("0.1i" = "#216577", "0.1j" = "#398DAA", "0.1k" = "#83AEC2", "0.1l" = "#526B98", "0.1m" = "#69AA9F",
                   "0.2h" = "#A65B43", "0.2i" = "#D16C50", "0.2j" = "#EAB078", "0.2k" = "#B28B4F", "0.2l" = "#D88BA7")
mouse_shapes <- setNames(rep(c(16, 15, 17, 18, 25), 2), names(mouse_colours))
ids <- sort(unique(unlist(lapply(datasets, function(d) as.character(d$MouseID)))))
if (!all(ids %in% names(mouse_colours))) {
  mouse_colours <- setNames(grDevices::hcl.colors(length(ids), "Dark 3"), ids)
  mouse_shapes <- setNames(rep(c(16, 15, 17, 18, 25), length.out = length(ids)), ids)
}
# Use a portable sans-serif font rather than requiring the macOS Quartz device.
base_theme <- theme_classic(base_size = 9, base_family = "sans") +
  theme(axis.title = element_text(face = "bold", size = 8), axis.text = element_text(colour = "black", size = 8),
        plot.title = element_text(face = "bold", size = 9, hjust = .5, margin = margin(b = 10)),
        plot.tag = element_text(face = "bold", size = 13), plot.tag.position = "topleft",
        axis.line = element_line(linewidth = .3), axis.ticks = element_line(linewidth = .3),
        plot.margin = margin(8, 10, 10, 10), legend.position = "none")
panel_order <- c("Absolute_SA", "Relative_SA", "Absolute_DI", "Relative_DI")
panel_titles <- c(Absolute_SA = "Absolute grip strength vs\nspontaneous alternation",
                  Relative_SA = "Relative grip strength vs\nspontaneous alternation",
                  Absolute_DI = "Absolute grip strength vs\nNOR discrimination index",
                  Relative_DI = "Relative grip strength vs\nNOR discrimination index")
units <- c(Absolute_SA = "percentage points per g", Relative_SA = "percentage points per g/g",
           Absolute_DI = "DI units per g", Relative_DI = "DI units per g/g")
coef_label <- function(nm, interaction = FALSE) paste0(if (interaction) "\u0394\u03b2" else "\u03b2", " (", units[[nm]], ")")
assemble <- function(plots) wrap_plots(plots, ncol = 2) + plot_annotation(tag_levels = "A")
export_figure <- function(plot, filename, height = 105, width = 180) {
  path <- file.path("outputs/figures", filename)
  pdf_device <- if (capabilities("cairo")) grDevices::cairo_pdf else grDevices::pdf
  ggsave(paste0(path, ".pdf"), plot = plot, device = pdf_device, width = width, height = height, units = "mm", bg = "white")
  ggsave(paste0(path, ".png"), plot = plot, width = width, height = height, units = "mm", dpi = 600, bg = "white")
}

# Added-variable plots: residualise both variables against the nuisance covariates.
# Confidence bands use the full-model SE and residual degrees of freedom.
prepare_adjusted <- function(model) {
  d <- model.frame(model)
  d$Adjusted_grip <- residuals(lm(Grip_within ~ MouseID + Age + Male_16wk + Male_25wk + Male_37wk, data = d))
  d$Adjusted_outcome <- residuals(lm(Outcome ~ MouseID + Age + Male_16wk + Male_25wk + Male_37wk, data = d))
  beta <- unname(coef(model)["Grip_within"])
  check <- unname(coef(lm(Adjusted_outcome ~ Adjusted_grip, data = d))["Adjusted_grip"])
  stopifnot(abs(check - beta) < 1e-8)
  se <- coef(summary(model))["Grip_within", "Std. Error"]
  x <- seq(min(d$Adjusted_grip), max(d$Adjusted_grip), length.out = 200)
  half_width <- qt(.975, df.residual(model)) * se * abs(x)
  list(data = d, band = data.frame(Adjusted_grip = x, Fitted = beta*x,
                                   Lower_CI = beta*x - half_width, Upper_CI = beta*x + half_width),
       validation = data.frame(Full_beta = beta, Partial_beta = check, Difference = check - beta))
}
adjusted <- lapply(FE_common_models, prepare_adjusted)
write_table(do.call(rbind, lapply(names(adjusted), function(nm) cbind(Dataset = nm, adjusted[[nm]]$validation))), "partial_regression_validation.csv")
plot_adjusted <- function(nm) {
  obj <- adjusted[[nm]]
  xlab <- if (grepl("^Absolute", nm)) "Adjusted absolute grip strength (g)" else "Adjusted relative grip strength (g/g)"
  ylab <- if (grepl("_SA$", nm)) "Adjusted spontaneous alternation (pp)" else "Adjusted NOR discrimination index"
  ggplot(obj$data, aes(Adjusted_grip, Adjusted_outcome)) +
    geom_ribbon(data = obj$band, aes(x = Adjusted_grip, ymin = Lower_CI, ymax = Upper_CI), inherit.aes = FALSE, fill = "grey75", alpha = .4) +
    geom_line(data = obj$band, aes(Adjusted_grip, Fitted), inherit.aes = FALSE, colour = "black", linewidth = .5) +
    geom_point(aes(colour = MouseID, shape = MouseID, fill = MouseID), size = 1.6) +
    scale_colour_manual(values = mouse_colours, limits = ids) + scale_fill_manual(values = mouse_colours, limits = ids) +
    scale_shape_manual(values = mouse_shapes, limits = ids) + labs(title = panel_titles[[nm]], x = xlab, y = ylab) + base_theme +
    theme(legend.position = "bottom", legend.title = element_blank(), legend.text = element_text(size = 7)) +
    guides(colour = guide_legend(nrow = 1), shape = guide_legend(nrow = 1), fill = guide_legend(nrow = 1))
}
adjusted_figure <- (wrap_plots(lapply(panel_order, plot_adjusted), ncol = 2, guides = "collect") + plot_annotation(tag_levels = "A")) & theme(legend.position = "bottom")
export_figure(adjusted_figure, "Figure_4_adjusted_associations", height = 170)

plot_sex <- function(nm) {
  d <- subset(FE_sex_slopes, Dataset == nm)
  d$Effect <- factor(d$Effect, levels = c("Male - female", "Female", "Male"))
  ggplot(d, aes(Estimate, Effect, colour = Effect, shape = Effect)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50", linewidth = .35) +
    geom_errorbar(aes(xmin = Lower_CI, xmax = Upper_CI), orientation = "y", width = .12, linewidth = .5) + geom_point(size = 3) +
    scale_colour_manual(values = c(Male = "#1B4F72", Female = "#C0392B", "Male - female" = "#333333")) +
    scale_shape_manual(values = c(Male = 16, Female = 16, "Male - female" = 18)) +
    scale_y_discrete(labels = c(Male = "Male", Female = "Female", "Male - female" = "Male \u2212 female"), expand = expansion(add = .6)) +
    labs(title = panel_titles[[nm]], x = coef_label(nm), y = NULL) + base_theme
}
export_figure(assemble(lapply(panel_order, plot_sex)), "Figure_5_sex_specific_slopes")

plot_sensitivity <- function(nm, results, interaction) {
  d <- subset(results, Dataset == nm)
  d$Method_label <- factor(ifelse(d$Singular, paste0(d$Method, "*"), d$Method),
                           levels = c("CR2-adjusted", "Mixed effects", "Mixed effects*", "Fixed effects"))
  ggplot(d, aes(Estimate, Method_label, shape = Method)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50", linewidth = .35) +
    geom_errorbar(aes(xmin = Lower_CI, xmax = Upper_CI), orientation = "y", width = .12, linewidth = .5) + geom_point(size = 3) +
    scale_shape_manual(values = c("Fixed effects" = 16, "Mixed effects" = 0, "CR2-adjusted" = 18)) +
    scale_y_discrete(expand = expansion(add = .6)) + labs(title = panel_titles[[nm]], x = coef_label(nm, interaction), y = NULL) + base_theme
}
export_figure(assemble(lapply(panel_order, plot_sensitivity, results = sensitivity_results$common, interaction = FALSE)), "A5_5_common_slope_sensitivity")
export_figure(assemble(lapply(panel_order, plot_sensitivity, results = sensitivity_results$interaction, interaction = TRUE)), "A5_6_interaction_sensitivity")

plot_LOMO <- function(nm, results, interaction) {
  d <- subset(results, Dataset == nm)
  d$Excluded_mouse <- factor(d$Excluded_mouse, levels = rev(ids))
  ggplot(d, aes(Estimate, Excluded_mouse, colour = Excluded_mouse, shape = Excluded_mouse, fill = Excluded_mouse)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50", linewidth = .5) +
    geom_vline(xintercept = unique(d$Full_beta), colour = "black", linewidth = .6) +
    geom_errorbar(aes(xmin = Lower_CI, xmax = Upper_CI), orientation = "y", width = .15, linewidth = .55) + geom_point(size = 2.8) +
    scale_colour_manual(values = mouse_colours) + scale_shape_manual(values = mouse_shapes) + scale_fill_manual(values = mouse_colours) +
    labs(title = panel_titles[[nm]], x = coef_label(nm, interaction), y = "Excluded mouse") + base_theme
}
export_figure(assemble(lapply(panel_order, plot_LOMO, results = LOMO_common_results, interaction = FALSE)), "A5_7_common_slope_LOMO", height = 145)
export_figure(assemble(lapply(panel_order, plot_LOMO, results = LOMO_interaction_results, interaction = TRUE)), "A5_8_interaction_LOMO", height = 145)

# Residual diagnostics added to mirror the four supplementary diagnostic figures.
# Diagnostic panel order follows the dissertation: absolute SA, absolute DI,
# relative SA, relative DI, with residual and Q-Q plots paired by row.
plot_diagnostics <- function(models) {
  order <- c("Absolute_SA", "Absolute_DI", "Relative_SA", "Relative_DI")
  plots <- unlist(lapply(order, function(nm) {
    m <- models[[nm]]
    d <- data.frame(Fitted = fitted(m), Residual = residuals(m))
    p <- ggplot(d, aes(Fitted, Residual)) + geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") + geom_point(size = 1.4) +
      labs(title = panel_titles[[nm]], x = "Fitted value", y = "Residual") + base_theme
    q <- ggplot(d, aes(sample = Residual)) + stat_qq(size = 1.4) + stat_qq_line(linetype = "dashed", colour = "grey50") +
      labs(title = "Normal Q-Q", x = "Theoretical quantiles", y = "Sample quantiles") + base_theme
    list(p, q)
  }), recursive = FALSE)
  assemble(plots)
}
export_figure(plot_diagnostics(FE_common_models), "A5_1_original_common_diagnostics", height = 240)
export_figure(plot_diagnostics(FE_interaction_models), "A5_2_original_interaction_diagnostics", height = 240)
export_figure(plot_diagnostics(log_common_models), "A5_3_log10_common_diagnostics", height = 240)
export_figure(plot_diagnostics(log_interaction_models), "A5_4_log10_interaction_diagnostics", height = 240)
