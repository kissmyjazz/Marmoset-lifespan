library(here)
library(tidyverse)
library(readr)
library(ggprism)
library(ggsci)

set.seed(3)


df <- readr::read_csv(here("processed_data", "amygdala_cell_counts.csv"))

df <- df |> dplyr::mutate(measurement_region = factor(measurement_region),
                    celltype = factor(celltype, levels = c("SST", "PV", "NPY")))


pvals <- df |> 
  dplyr::group_by(celltype) |> 
  rstatix::games_howell_test(Num.Detections ~ measurement_region) |> 
  rstatix::add_x_position(x = "measurement_region", dodge = 0.7)


p <- ggplot(df, aes(x = measurement_region, y = Num.Detections))

p <- p + ggbeeswarm::geom_beeswarm(
  aes(fill = celltype),
  dodge.width = 0.7, 
  shape = 21,
  cex = 2.5,
  size = 2
)

p <- p + facet_wrap(
  ~ celltype
)

p <- p + stat_summary(
  geom = "crossbar",
  fun = mean,
  position = position_dodge(0.7),
  colour = "dodgerblue2",
  linewidth = 0.4, width = 0.6,
  show.legend = FALSE
)

p <- p + add_pvalue(
  pvals, y.position = c(20.5, 22, 23.5, 26, 27.5, 29, 8, 9.5, 11), xmin = "xmin", xmax = "xmax", tip.length = 0.01, 
  fontface = "italic", lineend = "round", bracket.size = 0.5
)

p <- p + theme_prism(
  base_fontface = "plain", 
  base_line_size = 0.7, 
  base_family = "Arial"
)

p <- p + scale_x_discrete(
  guide = guide_prism_bracket(width = 0.20)
)

p <- p + scale_y_continuous(
  limits = c(-1, 35),
  expand = c(0, 0),
  breaks = seq(0, 35, 5),
  guide = "prism_offset"
) + 
  labs(y = "Cell count")

p <- p + theme(
  legend.position = "bottom",
  axis.title.x = element_blank(),
  strip.text = element_text(size = 14),
  legend.spacing.x = unit(0, "pt"),
  # Space above and below the legend lettering
  legend.text = element_text(
    lineheight = 1.2,
    margin = margin(t = 4, b = 4)
  ),
  
  # Padding around the legend and entire plot
  legend.margin = margin(t = 6, r = 6, b = 6, l = 6),
  plot.margin = margin(t = 10, r = 10, b = 15, l = 10)
)

p <- p + scale_fill_aaas() + guides(fill = guide_legend(override.aes = list(size = 3)))

p

ggsave(here("graphs", "ext_amy_cell_counts.png"), p, width = 8.5, height = 5, units = "in", dpi = 1200)
ggsave(here("graphs", "ext_amy_cell_counts.pdf"), p, width = 8.5, height = 5, units = "in", device = grDevices::cairo_pdf)

