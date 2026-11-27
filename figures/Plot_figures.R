# Extract the figure package and run Rscript Plot_figures.R from that directory.
# Figures use the CSVs in data/. Genomic counts and statistics are not refitted here.
library(ggplot2)
library(patchwork)
ink <- "#193546"
teal <- "#156D80"
ochre <- "#A54B24"
genes <- c("DES", "CNN1", "OGN", "LGALS7B")
base_theme <- theme_classic(base_size = 12) +
  theme(axis.title = element_text(colour = ink), axis.text = element_text(colour = ink),
        strip.background = element_rect(fill = "#E7F0F1", colour = NA),
        strip.text = element_text(face = "bold", colour = ink),
        legend.position = "bottom", legend.title = element_blank(),
        plot.margin = margin(6, 10, 5, 7))
save_figure <- function(name, plot, width, height) {
  ggsave(paste0(name, ".png"), plot, width = width, height = height,
         dpi = 320, device = ragg::agg_png, bg = "white")
  ggsave(paste0(name, ".pdf"), plot, width = width, height = height,
         device = grDevices::pdf, useDingbats = FALSE, bg = "white")
}
stage <- read.csv("data/Figure_1.csv")
stage <- stage[order(stage$Spearman_rho, decreasing = TRUE), ]
stage$Gene <- factor(stage$Gene, levels = rev(stage$Gene))
stage$half <- rep(c("Higher unadjusted correlations", "Lower unadjusted correlations"), c(13, 12))
model_names <- c("Unadjusted", "Histology-adjusted")
marks <- rbind(transform(stage, Model = model_names[1], rho = Spearman_rho),
               transform(stage, Model = model_names[2], rho = Partial_Spearman_rho))
marks$Model <- factor(marks$Model, levels = model_names)
p <- ggplot(stage, aes(y = Gene)) +
  geom_vline(xintercept = 0, colour = "#9AA7AC", linetype = "dashed") +
  geom_segment(aes(x = Spearman_rho, xend = Partial_Spearman_rho, yend = Gene),
               linewidth = 0.7, colour = "#98A7AC") +
  geom_point(data = marks, aes(x = rho, colour = Model, shape = Model), size = 2.6) +
  scale_colour_manual(values = c(teal, ochre), breaks = model_names) +
  scale_shape_manual(values = c(16, 17), breaks = model_names) +
  guides(shape = "none", colour = guide_legend(override.aes = list(shape = c(16, 17)))) +
  facet_wrap(~half, scales = "free_y") +
  scale_x_continuous(limits = c(-0.15, 0.23), breaks = c(-0.1, 0, 0.1, 0.2)) +
  labs(x = "Rank correlation with ordered FIGO stage", y = NULL) + base_theme
save_figure("Figure_1", p, 8, 4.35)

tissue <- read.csv("data/Figure_2.csv")
plot_composition <- function(column, axis_title, point_colour, ticks) {
  specimens <- tissue[is.finite(tissue[[column]]), ]
  long <- do.call(rbind, lapply(genes, function(g) {
    data.frame(Gene = g, Score = specimens[[column]], Expression = specimens[[g]])
  }))
  long$Gene <- factor(long$Gene, levels = genes)
  ggplot(long, aes(Score, Expression)) + geom_point(size = 0.85, alpha = 0.48, colour = point_colour) +
    facet_wrap(~Gene, nrow = 1) + scale_x_continuous(breaks = ticks) +
    scale_y_continuous(limits = range(unlist(tissue[genes]), finite = TRUE)) +
    labs(x = axis_title, y = "Expression (VST)") + base_theme +
    theme(axis.text.x = element_text(size = 9))
}
stroma <- plot_composition("StromalScore", "ESTIMATE stromal score (RNA signature, n = 304)", teal, c(2000, 5000, 8000))
purity <- plot_composition("absolute_purity", "ABSOLUTE tumour purity (DNA-based fraction, n = 178)", ochre, c(0.25, 0.50, 0.75))
save_figure("Figure_2", stroma / purity, 8.1, 5.1)

survival <- read.csv("data/Figure_3.csv")
survival$Model <- factor(survival$Model, levels = rev(survival$Model))
p <- ggplot(survival, aes(HR, Model)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "#87969E") +
  geom_segment(aes(x = CI_Lower, xend = CI_Upper, yend = Model), colour = teal, linewidth = 1) +
  geom_point(colour = ink, size = 3) +
  scale_x_log10(limits = c(0.48, 1.6), breaks = c(0.5, 0.65, 0.8, 1, 1.25, 1.5)) +
  labs(x = "Hazard ratio per SD of DES expression (log scale)", y = NULL) + base_theme
save_figure("Figure_3", p, 7.8, 2.75)

probe <- read.csv("data/Figure_S1.csv")
probe$Grade <- factor(probe$Grade, c("Normal", "CIN1", "CIN2", "CIN3", "Cancer"))
subsets <- rbind(transform(probe, Subset = "All specimens (n = 128)"),
                 transform(subset(probe, Preparation == "Laser capture"), Subset = "Laser capture only (n = 120)"))
p <- ggplot(subsets, aes(Grade, Signal)) +
  geom_boxplot(outlier.shape = NA, fill = NA, colour = "#667780", linewidth = 0.5, width = 0.52) +
  geom_point(aes(colour = Preparation, shape = Preparation),
             position = position_jitter(width = 0.13, height = 0, seed = 12), size = 1.6, alpha = 0.72) +
  scale_colour_manual(values = c(teal, ochre)) + facet_wrap(~Subset) +
  labs(x = NULL, y = "Shared-probe expression (206400_at)") + base_theme
save_figure("Figure_S1", p, 8, 3.8)
