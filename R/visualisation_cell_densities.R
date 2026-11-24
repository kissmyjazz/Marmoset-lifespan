library(here)
library(tidyverse)
library(readr)
library(ggstatsplot)
library(patchwork)

set.seed(3)


df <- readr::read_csv(here("processed_data", "cell_counts.csv"))

df_census <- readr::read_csv(here("processed_data", "marmoset_census.csv")) |> 
  dplyr::select(marmoset = name, sex, age = group) |> 
  dplyr::mutate(sex = factor(sex),
                age = factor(age))

df <- df |> 
  dplyr::mutate(marmoset = factor(marmoset),
                measurement_region = factor(measurement_region),
                celltype = factor(celltype))

df <- df |> left_join(df_census)

# Parvalbumin -------------------------------------------------------------

df_pv_sum <- df |> 
  dplyr::filter(celltype == "PV") |> 
  dplyr::group_by(marmoset, measurement_region, celltype) |> 
  summarise(cell_density = mean(cell_density),
            NeuN_density = mean(NeuN_density),
            NeuN_counts = mean(NeuN_counts),
            NeuN_area = mean(NeuN_area),
            densities_ratio = mean(densities_ratio),
            sex = first(sex),
            age = first(age), .groups = "drop")

# area 46 infragranualar
df_pv_46i_sum <- df_pv_sum |> 
  dplyr::filter(measurement_region == "46-infragranular")

p_pv_46i <- plot_density(df_pv_46i_sum, title = "PV-immunoreactive cell densities in deep layers of area 46")

# area 8aV infragranualar
df_pv_8avi_sum <- df_pv_sum |> 
  dplyr::filter(measurement_region == "8Av-infragranular")

p_pv_8avi <- plot_density(df_pv_8avi_sum, title = "PV-immunoreactive cell densities in deep layers of area 8aV") +
  theme(axis.title.y  = element_blank())


# Somatostatin ------------------------------------------------------------

df_sst_sum <- df |> 
  dplyr::filter(celltype == "SST") |> 
  dplyr::group_by(marmoset, measurement_region, celltype) |> 
  summarise(cell_density = mean(cell_density),
            NeuN_density = mean(NeuN_density),
            NeuN_counts = mean(NeuN_counts),
            NeuN_area = mean(NeuN_area),
            densities_ratio = mean(densities_ratio),
            sex = first(sex),
            age = first(age), .groups = "drop")

# area 46 infragranualar
df_sst_46i_sum <- df_sst_sum |> 
  dplyr::filter(measurement_region == "46-infragranular")

p_sst_46i <- plot_density(df_sst_46i_sum, title = "SST-immunoreactive cell densities in deep layers of area 46")

# area 8aV infragranualar
df_sst_8avi_sum <- df_sst_sum |> 
  dplyr::filter(measurement_region == "8Av-infragranular")

p_sst_8avi <- plot_density(df_sst_8avi_sum, title = "SST-immunoreactive cell densities in deep layers of area 8aV") +
  theme(axis.title.y  = element_blank())


# Combined plot -----------------------------------------------------------
p_combined <- (p_pv_46i | p_pv_8avi) / (p_sst_46i | p_sst_8avi)

p_combined

ggsave(here("graphs", "pv_sst_46i_8avi.png"), p_combined, width = 6.929, height = 4.331, units = "in", dpi = 1200)
ggsave(here("graphs", "pv_sst_46i_8avi.pdf"), p_combined, width = 6.929, height = 4.331, units = "in", device = grDevices::cairo_pdf)

# ggplot theme ------------------------------------------------------------

theme_jneurosci <- function(base_size = 7, base_family = "Arial") {
  theme_classic(base_size = base_size, base_family = base_family) %+replace%
    theme(
      axis.line        = element_line(colour = "black", linewidth = 0.35),
      axis.ticks       = element_line(colour = "black", linewidth = 0.35),
      axis.ticks.length = unit(1.5, "mm"),
      axis.text        = element_text(colour = "black", size = base_size),
      axis.title       = element_text(colour = "black", size = base_size + 1),
      legend.title     = element_text(size = base_size),
      legend.text      = element_text(size = base_size),
      legend.key.size  = unit(3, "mm"),
      legend.background = element_blank(),
      strip.background = element_blank(),
      strip.text       = element_text(size = base_size + 1, face = "bold"),
      panel.grid       = element_blank(),
      plot.title       = element_text(size = base_size + 1, hjust = 0),
      plot.margin      = margin(4, 4, 4, 4),
      axis.text.y.right  = element_blank(),
      axis.ticks.y.right = element_blank(),
      axis.title.y.right = element_blank(),
      axis.line.y.right  = element_blank()
    )
}


# plotting function -------------------------------------------------------

plot_density <- function(df, title) {
  p <- ggbetweenstats(
    data  = df,
    x     = age,
    y     = cell_density,
    xlab  = "",
    ylab  = expression("cells/mm "^{2}),
    title = title,
    results.subtitle = FALSE,
    ggtheme = theme_jneurosci(),
    palette = "ggsci::default_aaas",
    point.args = list(
      position = position_jitterdodge(dodge.width = 0.4),
      alpha = 0.4, size = 1, stroke = 0, na.rm = TRUE
    ),
    bf.message = FALSE,
    centrality.label.args = list(size = 1.5, nudge_x = c(0.4, 0.4, 0.8), segment.linetype = 4,
         min.segment.length = 0, force = 2),
    centrality.point.args = list(size = 1.6, color = "darkred")
  )
  
  # remove the boxplot layer (the vertical bar), if present
  is_box <- vapply(p$layers, function(l) inherits(l$geom, "GeomBoxplot"), logical(1))
  p$layers <- p$layers[!is_box]
  
  p
}

