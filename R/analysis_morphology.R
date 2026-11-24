library(here)
library(tidyverse)
library(readr)
library(glmmTMB)
library(performance)

set.seed(3)

df <- readr::read_rds(here("processed_data", "cell_morphology.rds"))

df_census <- readr::read_csv(here("processed_data", "marmoset_census.csv")) |> 
  dplyr::select(marmoset = name, sex, age = group) |> 
  dplyr::mutate(sex = factor(sex),
                age = factor(age))

df <- df |> 
  dplyr::mutate(marmoset = factor(marmoset),
                measurement_region = factor(measurement_region),
                celltype = factor(celltype))

df <- df |> left_join(df_census)

ctrl_long <- glmmTMBControl(
  optCtrl = list(
    iter.max = 10000,
    eval.max = 10000
  )
)

# Area-NeuN ---------------------------------------------------------------

df_neun <- df |> 
  dplyr::filter(celltype == "NeuN", Area.µm.2 > 10L, Area.µm.2 < 1000L)

m_neun1 <- glmmTMB(
  log(Area.µm.2) ~
    age * measurement_region +
    (1 | marmoset) +
    (1 | Image) +
    (1 | Image:measurement_region),
  control = ctrl_long,
  family = gaussian(),
  data = df_neun
)

check_model(m_neun1)

summary(m_neun1)

readr::write_rds(m_neun1, here("R", "models", "m_neun.rds"))

df_neun_old <- df_neun

df_neun_old$age <- relevel(
  factor(df_neun$age),
  ref = "old"
)

m_neun1_old <- update(
  m_neun1,
  data = df_neun_old
)

summary(m_neun1_old)

# Area-PV -----------------------------------------------------------------

df_pv <- df |> 
  dplyr::filter(celltype == "PV", Area.µm.2 > 10L, Area.µm.2 < 1000L)

m_pv1 <- glmmTMB(
  log(Area.µm.2) ~
    age * measurement_region +
    (1 | marmoset) +
    (1 | Image) +
    (1 | Image:measurement_region),
  control = ctrl_long,
  family = gaussian(),
  data = df_pv
)

check_model(m_pv1)

summary(m_pv1)

readr::write_rds(m_pv1, here("R", "models", "m_pv.rds"))

df_pv_old <- df_pv

df_pv_old$age <- relevel(
  factor(df_pv$age),
  ref = "old"
)

m_pv1_old <- update(
  m_pv1,
  data = df_pv_old
)

summary(m_pv1_old)

# Area-SST ----------------------------------------------------------------

df_sst <- df |> 
  dplyr::filter(celltype == "SST", Area.µm.2 > 10L, Area.µm.2 < 1000L)

m_sst1 <- glmmTMB(
  log(Area.µm.2) ~
    age * measurement_region +
    (1 | marmoset) +
    (1 | Image) +
    (1 | Image:measurement_region),
  control = ctrl_long,
  family = gaussian(),
  data = df_sst
)

check_model(m_sst1)

summary(m_sst1)

readr::write_rds(m_sst1, here("R", "models", "m_sst.rds"))

# Area-NPY ----------------------------------------------------------------

df_npy <- df |> 
  dplyr::filter(celltype == "NPY", Area.µm.2 > 10L, Area.µm.2 < 1000L)

m_npy1 <- glmmTMB(
  log(Area.µm.2) ~
    age * measurement_region +
    (1 | marmoset) +
    (1 | Image) +
    (1 | Image:measurement_region),
  control = ctrl_long,
  family = gaussian(),
  data = df_npy
)

check_model(m_npy1)

summary(m_npy1)

readr::write_rds(m_npy1, here("R", "models", "m_npy.rds"))

# Area-NPY_SST ------------------------------------------------------------

df_npy_sst <- df |> 
  dplyr::filter(celltype == "NPY_SST", Area.µm.2 > 10L, Area.µm.2 < 1000L)

m_npy_sst1 <- glmmTMB(
  log(Area.µm.2) ~
    age * measurement_region +
    (1 | marmoset) +
    (1 | Image) +
    (1 | Image:measurement_region),
  control = ctrl_long,
  family = gaussian(),
  data = df_npy_sst
)

check_model(m_npy_sst1)

summary(m_npy_sst1)

readr::write_rds(m_npy_sst1, here("R", "models", "m_npy_sst.rds"))

# Area-VIP ----------------------------------------------------------------

df_vip <- df |> 
  dplyr::filter(celltype == "VIP", Area.µm.2 > 10L, Area.µm.2 < 1000L)

m_vip1 <- glmmTMB(
  log(Area.µm.2) ~
    age * measurement_region +
    (1 | marmoset) +
    (1 | Image) +
    (1 | Image:measurement_region),
  control = ctrl_long,
  family = gaussian(),
  data = df_vip
)

check_model(m_vip1)

summary(m_vip1)

readr::write_rds(m_vip1, here("R", "models", "m_vip.rds"))


