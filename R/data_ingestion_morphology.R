library(here)
library(tidyverse)
library(readr)
library(arrow)

path <- here("raw_data") |> normalizePath()

# regex patterns
marmoset_rgx <- "^[^_]+"

# Get all tsv files in the folder
data_files_ann <- list.files(path = path, pattern = "*_det.tsv$",
                             full.names = TRUE, recursive = TRUE)

named_data_files_ann <- purrr::set_names(data_files_ann, nm = str_extract(data_files_ann, 
                                                                          pattern = "/(.+)\\.tsv$"))

df <- named_data_files_ann |>
  map_dfr(read_tsv, skip_empty_rows = TRUE, name_repair = "universal_quiet", col_types = "fff__nnnnnn") |>
  dplyr::mutate(marmoset = str_extract(Image, marmoset_rgx) |> factor(), .after = Image) |>
  dplyr::mutate(layer = dplyr::case_when(str_detect(Parent, "-supragranular") ~ "supragranular",
                                         str_detect(Parent, "-infragranular") ~ "infragranular",
                                         str_detect(Parent, "-wm") ~ "wm",
                                         .default = Parent),
                brain_region = str_extract(Parent, "[^-]+")) |>
  dplyr::rename(measurement_region = Parent, celltype = Classification)


# For some marmosets more than 3 sections were processed. In these few cases I
# remove extra sections from the final data set.

exclude <- c("Atticus_W4_S1", "Atticus_W4_S2", "Atticus_W4_S3", "Triton_W5_S2",
             "Usopp_W17_S1", "Usopp_W17_S2", "Usopp_W17_S3", "Walnut_W10_S5_V1missing",
             "Atticus_W4_S1_NeuN", "Atticus_W4_S2_NeuN", "Atticus_W4_S3_NeuN", 
             "Usopp_W17_S1_NeuN", "Usopp_W17_S2_NeuN", "Usopp_W17_S4_NeuN",
             "Cake_W12_S2_NeuN", "Salacia_W9_S2_VIP", "Salacia_W9_S3_VIP",
             "Walnut_W10_S2_VIP", "Walnut_W10_S3_VIP")

celltype_order <- c("NeuN", "PV", "NPY", "SST", "NPY_SST", "VIP")

df2 <- df |> dplyr::arrange(Image) |> 
  dplyr::filter(!Image %in% exclude) |> 
  dplyr::mutate(section = str_extract(Image, "S\\d+.*")) |> 
  dplyr::arrange(marmoset, celltype, section, measurement_region) |> 
  # order sections for each marmoset and cell type and assign them sequential numbers 
  # to match sections across series
  dplyr::group_by(marmoset, celltype) |> 
  dplyr::mutate(section_id = dense_rank(parse_number(section))) |> 
  dplyr::ungroup() |> 
  dplyr::arrange(marmoset, section_id, measurement_region, factor(celltype, levels = celltype_order))

readr::write_rds(df2, here("processed_data", "cell_morphology.rds"))
