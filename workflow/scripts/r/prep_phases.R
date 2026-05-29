library(here)
library(tidyverse)
library(drc)

if(!exists("peaks_fit")){
  peaks_fit = read_tsv(here("data", "processed", "tidydata", "peaks_fit.tsv"), show_col_types = FALSE)
}

frac_phase = peaks_fit %>% 
  filter(
    !((samp == "JWM0069") & (temp ==75) & (phase == "la"))
  ) %>% 
  filter(ord == 1) %>% 
  mutate(phase = phase %>% factor(., levels = names(chroma_phase))) %>% 
  group_by(lipid_guest, ts, samp, temp, press, pdir, phase) %>% 
  summarise(iq = mean(iq)) %>% 
  group_by(samp, lipid_guest, ts, temp, phase) %>% 
  mutate(frac = iq/max(iq)) %>% 
  group_by(samp, lipid_guest, ts, temp, press, pdir) %>%
  mutate(frac = frac/sum(frac)) %>% 
  arrange(samp, lipid_guest, ts, temp, pdir, phase, press) %>% 
  ungroup() %>% 
  complete(nesting(samp, lipid_guest, ts, temp, press, pdir), phase, fill = list("frac" = 0)) %>% 
  group_by(samp, lipid_guest, ts, temp, phase) %>%
  filter(max(frac) > 0)

frac_trans = frac_phase %>% 
  group_by(samp, lipid_guest, ts, temp, press, pdir) %>% 
  arrange(desc(phase)) %>% 
  mutate(frac = cumsum(frac)) %>% 
  filter(phase != "hii") %>% 
  group_by(samp, lipid_guest, ts, temp, phase, pdir) %>% 
  arrange(press) %>% 
  filter(
    ((frac == 0) & (lead(frac) > 0)) |
      ((frac > 0) & ((frac > lag(frac)) | is.na(lag(frac))))
  ) %>% 
  # not truly recursive, so we have to do it twice :^P
  filter(
    ((frac == 0) & (lead(frac) > 0)) |
      ((frac > 0) & ((frac > lag(frac)) | is.na(lag(frac))))
  )

fits_trans = frac_trans %>% 
  group_by(lipid_guest, ts, samp, temp, pdir) %>% 
  mutate(npress = press %>% unique() %>% length()) %>% 
  group_by(lipid_guest, ts, samp, temp) %>%
  mutate(wt = max(npress)/npress) %>% 
  mutate(phase = phase %>% factor(., levels = names(chroma_phase))) %>% 
  arrange(phase) %>% 
  group_by(phase, .add = TRUE) %>% 
  summarise(
    mod = drm(
      data = cur_data(),
      formula = frac ~ press,
      type = "binomial",
      weights = wt,
      fct = LL.5(fixed = c(NA, 0, 1, NA, NA))
    ) %>% list(),
    aic = mod[[1]]$AIC,
    resps = tibble(frac = seq(0.01, 0.99, 0.001)) %>% list(),
    preds = ED(
      mod[[1]], 
      resps[[1]]$frac*100, 
    ) %>% 
      bind_cols(resps[[1]]) %>% 
      rename(
        press     = "Estimate",
        press_sem = `Std. Error`
      ) %>% 
      list()
  ) %>% 
  dplyr::select(-resps) %>% 
  unnest(preds) %>% 
  filter(between(press, min(frac_phase$press), max(frac_phase$press))) %>% 
  bind_rows(
    .,
    {.} %>% 
      group_by(phase, .add = TRUE) %>% 
      reframe(
        press = range(frac_phase$press),
        frac = predict(mod[[1]], newdata = data.frame(press = press), se.fit = FALSE)
      )
  ) %>% 
  mutate(phase = phase %>% factor(., levels = chroma_phase %>% names()))

# run out the fits and conf intervals using link scale:
# https://fromthebottomoftheheap.net/2018/12/10/confidence-intervals-for-glms/

# helper for centered numerical deriv
dydx = function(x, y){
  dy_lag = y-lag(y)
  dx_lag = x-lag(x)
  dy_led = lead(y)-y
  dx_led = lead(x)-x
  ((dy_lag/dx_lag) + (dy_led/dx_led))/2
}

# calculate pressure ranges at halfway points and inflection points
infl_trans = fits_trans %>% 
  group_by(samp, lipid_guest, ts, temp, phase) %>%
  dplyr::select(-mod) %>% 
  arrange(samp, phase, press) %>% 
  {bind_rows(
    {.} %>% 
      filter(frac == 0.5) %>% 
      mutate(type_trans = "half"),
    {.} %>% 
      mutate(dpress = dydx(frac, press)) %>% 
      filter(abs(dpress) == min(abs(dpress), na.rm = TRUE)) %>% 
      # consolidate "flat" regions
      group_by(dpress, .add=TRUE) %>% 
      summarise(
        across(everything(), mean),
        type_trans = "infl"
      )
  )} %>% 
  arrange(type_trans, samp, lipid_guest, ts, temp, phase, press)
