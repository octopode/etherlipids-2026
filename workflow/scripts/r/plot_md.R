library(here)
library(tidyverse)

source(here("workflow", "scripts", "r", "plot_helpers.R"))
# The active Fig. 4 MD panels only need the landmark distances.
positions_midpln = read_csv(here("data", "processed", "tidydata", "md_locs.csv")) %>% 
  dplyr::rename(
    what = var,
    where = val
  ) %>% 
  # convert to Å!
  mutate(across(c(where, err), function(x){10*x})) %>% 
  # replace unspecified errors with 0
  replace_na(list(err = 0))

distances = positions_midpln %>% 
  mutate(
    what = factor(what, 
      levels = c("PO4", "lpln", "C21", "C31", "npln")
    ),
    lipid = lipid %>% factor(., levels = c(
      "POPE-DAG", 
      "POPE-AEG",
      "POPE-DEG",
      "SOPE-DAG", 
      "SOPE-APG"
    ))
  ) %>% 
  full_join(
  {.},
  {.},
  by = c("lipid", "press"),
  relationship = "many-to-many"
) %>% 
  filter(what.y != what.x) %>% 
  mutate(
    dist = where.y - where.x,
    err  = sqrt(err.x**2 + err.y**2)
  )
