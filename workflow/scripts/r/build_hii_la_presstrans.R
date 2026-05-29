library(tidyverse)
library(drc)

peaks_fit_path = Sys.getenv("SMK_INPUT_peaks_fit")
output_path = Sys.getenv("SMK_OUTPUT_tsv")
log_path = Sys.getenv("SMK_LOG_1")

if(log_path != ""){
  dir.create(dirname(log_path), recursive = TRUE, showWarnings = FALSE)
  zz = file(log_path, open = "wt")
  sink(zz)
  sink(zz, type = "message")
  on.exit({
    sink(type = "message")
    sink()
    close(zz)
  }, add = TRUE)
}

chroma_phase = c(
  hii = "#ECBD95",
  qii = "#EF8E6D",
  la = "#E4DECE",
  lb = "#9BB1BB"
)

dydx = function(x, y){
  dy_lag = y - lag(y)
  dx_lag = x - lag(x)
  dy_lead = lead(y) - y
  dx_lead = lead(x) - x
  ((dy_lag / dx_lag) + (dy_lead / dx_lead)) / 2
}

peaks_fit = read_tsv(peaks_fit_path, show_col_types = FALSE)

frac_phase = peaks_fit %>%
  filter(!((samp == "JWM0069") & (temp == 75) & (phase == "la"))) %>%
  filter(ord == 1) %>%
  mutate(phase = factor(phase, levels = names(chroma_phase))) %>%
  group_by(lipid_guest, ts, samp, temp, press, pdir, phase) %>%
  summarise(iq = mean(iq), .groups = "drop") %>%
  group_by(samp, lipid_guest, ts, temp, phase) %>%
  mutate(frac = iq / max(iq)) %>%
  group_by(samp, lipid_guest, ts, temp, press, pdir) %>%
  mutate(frac = frac / sum(frac)) %>%
  arrange(samp, lipid_guest, ts, temp, pdir, phase, press) %>%
  ungroup() %>%
  complete(nesting(samp, lipid_guest, ts, temp, press, pdir), phase, fill = list(frac = 0)) %>%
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
  filter(
    ((frac == 0) & (lead(frac) > 0)) |
      ((frac > 0) & ((frac > lag(frac)) | is.na(lag(frac))))
  )

fits_trans = frac_trans %>%
  group_by(lipid_guest, ts, samp, temp, pdir) %>%
  mutate(npress = n_distinct(press)) %>%
  group_by(lipid_guest, ts, samp, temp) %>%
  mutate(wt = max(npress) / npress) %>%
  mutate(phase = factor(phase, levels = names(chroma_phase))) %>%
  arrange(phase) %>%
  group_by(phase, .add = TRUE) %>%
  summarise(
    mod = list(
      drm(
        data = pick(everything()),
        formula = frac ~ press,
        type = "binomial",
        weights = wt,
        fct = LL.5(fixed = c(NA, 0, 1, NA, NA))
      )
    ),
    resps = list(tibble(frac = seq(0.01, 0.99, 0.001))),
    preds = list({
      suppressWarnings(capture.output(
        ed_tbl <- ED(mod[[1]], resps[[1]]$frac * 100),
        file = NULL
      ))
      ed_tbl %>%
        bind_cols(resps[[1]]) %>%
        rename(
          press = Estimate,
          press_sem = `Std. Error`
        )
    }),
    .groups = "drop"
  ) %>%
  dplyr::select(-resps) %>%
  unnest(preds) %>%
  filter(between(press, min(frac_phase$press), max(frac_phase$press))) %>%
  mutate(phase = factor(phase, levels = names(chroma_phase)))

half_trans = fits_trans %>%
  group_by(samp, lipid_guest, ts, temp, phase) %>%
  dplyr::select(-mod) %>%
  arrange(samp, phase, press) %>%
  filter(frac == 0.5) %>%
  mutate(type_trans = "half") %>%
  ungroup()

infl_only = fits_trans %>%
  group_by(samp, lipid_guest, ts, temp, phase) %>%
  dplyr::select(-mod) %>%
  arrange(samp, phase, press) %>%
  mutate(dpress = dydx(frac, press)) %>%
  filter(abs(dpress) == min(abs(dpress), na.rm = TRUE)) %>%
  group_by(samp, lipid_guest, ts, temp, phase, dpress) %>%
  summarise(across(everything(), mean), type_trans = "infl", .groups = "drop")

infl_trans = bind_rows(half_trans, infl_only) %>%
  arrange(type_trans, samp, lipid_guest, ts, temp, phase, press)

hii_la_presstrans = infl_trans %>%
  filter(temp == 75, type_trans == "infl", ts == 0, lipid_guest != "POPE-AEG") %>%
  group_by(samp, lipid_guest, ts, temp) %>%
  filter(
    (phase %in% c("la", "qii")) |
      ((phase == "lb") & !any(phase %in% c("la", "qii")))
  ) %>%
  ungroup() %>%
  group_by(lipid_guest, temp, ts) %>%
  arrange(samp) %>%
  filter(samp == last(samp)) %>%
  ungroup() %>%
  transmute(
    samp,
    lipid_guest,
    ts,
    temp,
    press_trans = press,
    press_trans_sem = press_sem
  )

dir.create(dirname(output_path), recursive = TRUE, showWarnings = FALSE)
write_tsv(hii_la_presstrans, output_path)
