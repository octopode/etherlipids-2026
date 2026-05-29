library(tidyverse)

input_path = Sys.getenv("SMK_INPUT_peaks_fit")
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

peaks_fit = read_tsv(input_path, show_col_types = FALSE)

qvals_hii_purewater = peaks_fit %>%
  filter(!str_detect(lipid_guest, "DOPI")) %>%
  filter(ord == 1) %>%
  group_by(fname, samp, lipid_guest, frac_guest, ts, temp, press, pdir, rep) %>%
  filter(
    all(phase == "hii") |
      ((samp == "JWM0064") & (pdir == "up") & (press == 200) & (phase == "hii"))
  ) %>%
  ungroup() %>%
  filter(!((samp == "JWL0322") & (press > 2000))) %>%
  filter(!((samp == "JWM0005") & (press > 1000))) %>%
  filter(!(samp %in% c("JWM0017"))) %>%
  group_by(samp, lipid_guest, frac_guest, ts, press, temp, pdir) %>%
  filter(rep > max(rep) - 3) %>%
  ungroup() %>%
  transmute(
    samp,
    q,
    temp,
    press,
    pdir,
    rep,
    lipid_guest,
    frac_guest = if_else(lipid_guest == "DOPE-DAG", 0, frac_guest),
    ts,
    fname
  )

dir.create(dirname(output_path), recursive = TRUE, showWarnings = FALSE)
write_tsv(qvals_hii_purewater, output_path)
