library(here)
library(tidyverse)

source(here("workflow", "scripts", "r", "plot_helpers.R"))

dir_dsc = smk_path(
  "params",
  "dsc_dir",
  here("data", "raw", "dsc")
)

files_dsc = list.files(dir_dsc, ".txt", full.names = TRUE)

calc_fwhm = function(x, y){
  if(length(x) < 3 || all(!is.finite(y))){
    return(NA_real_)
  }
  half_max = max(y, na.rm = TRUE) / 2
  above = which(y >= half_max)
  if(length(above) < 2){
    return(NA_real_)
  }
  left_idx = above[[1]]
  right_idx = above[[length(above)]]
  left_x = if(left_idx <= 1){
    x[[left_idx]]
  } else {
    approx(y[c(left_idx - 1, left_idx)], x[c(left_idx - 1, left_idx)], xout = half_max)$y
  }
  right_x = if(right_idx >= length(x)){
    x[[right_idx]]
  } else {
    approx(y[c(right_idx, right_idx + 1)], x[c(right_idx, right_idx + 1)], xout = half_max)$y
  }
  as.numeric(right_x - left_x)
}

data_dsc = files_dsc %>% 
  read_tsv(
    skip = 1,
    id = "fname",
    col_names = c(
      "temp",  # (°C)
      "rate",  # heating rate
      "base",  # baseline
      "power", # heating power
      "watch", # elapsed time (s)
      "press", # headspace pressure
      "bsub"   # baseline-subtracted rate
    )
  ) %>% 
  mutate(across(fname, basename)) %>% 
  separate(fname, into = c("cclass", "bbone"), remove = FALSE) %>% 
  mutate(
    lipid = paste(cclass, bbone, sep = '-'),
    bbone = bbone %>% factor(levels = names(chroma_bbone))
  )

data_dsc_norm = data_dsc %>% 
  filter(between(temp, 22.5, 32)) %>% 
  group_by(fname) %>% 
  mutate(
    bsub = bsub / max(bsub),
    # mark peaks
    peak = bsub == max(bsub),
    tm   = temp[which(peak == TRUE)]
  ) %>% 
  filter(between(temp, tm-2, tm+2))
data_dsc_fwhm = data_dsc_norm %>% 
  group_by(fname, cclass, bbone, lipid, tm) %>% 
  summarise(fwhm = calc_fwhm(temp, bsub), .groups = "drop")
