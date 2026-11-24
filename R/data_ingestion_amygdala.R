library(here)
library(tidyverse)
library(readr)
library(arrow)

path <- here("amygdala_data") |> normalizePath()

# regex patterns
marmoset_rgx <- "^[^_]+"

# Get all tsv files in the folder
data_files_ann <- list.files(path = path, pattern = "*_ann.tsv$",
                             full.names = TRUE, recursive = TRUE)

named_data_files_ann <- purrr::set_names(data_files_ann, nm = str_extract(data_files_ann, 
                                                                          pattern = "/(.+)\\.tsv$"))

df <- named_data_files_ann |>
  map_dfr(read_tsv, skip_empty_rows = TRUE, col_types = "ccddddiiiiiii", name_repair = "universal_quiet") |>
  dplyr::mutate(marmoset = str_extract(Image, marmoset_rgx) |> factor(), .after = Image) |>
  dplyr::mutate(celltype = dplyr::case_when(!is.na(`Num.NPY`) ~ "NPY",
                                            !is.na(`Num.SST`) ~ "SST",
                                            !is.na(`Num.PV`) ~ "PV", .ptype = "factor")) |>
  dplyr::rename(measurement_region = Name) |>
  dplyr::select(-all_of(c("Num.NPY", "Num.SST", "Num.PV"))) |>
  dplyr::select(-c("Centroid.X.µm", "Centroid.Y.µm", "Perimeter.µm")) |> 
  dplyr::distinct()

readr::write_csv(df, here("processed_data", "amygdala_cell_counts.csv"))