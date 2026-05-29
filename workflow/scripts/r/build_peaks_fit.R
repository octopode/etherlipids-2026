library(tidyverse)

metadata_path = Sys.getenv("SMK_INPUT_metadata")
profiles_dir = Sys.getenv("SMK_INPUT_profiles_dir")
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

read_saxs_profiles = function(files){
  read_delim(
    files,
    delim = "  ",
    comment = "#",
    col_names = c("q", "iq", "err"),
    col_types = cols(
      q = col_double(),
      iq = col_double(),
      err = col_double()
    ),
    id = "fname"
  ) %>%
    mutate(fname = basename(fname))
}

tidyglance = function(mod){
  bind_cols(
    broom::tidy(mod),
    broom::glance(mod) %>%
      dplyr::select(-any_of(c("statistic", "p.value", "logLik")))
  )
}

find_peaks_local = function(x, span, ignore_threshold, strict = FALSE){
  n = length(x)
  half_window = floor(span / 2)
  peaks = rep(FALSE, n)
  for(i in seq.int(half_window + 1L, n - half_window)){
    if(is.na(x[[i]])){
      next
    }
    lo = i - half_window
    hi = i + half_window
    window = x[lo:hi]
    window_max = max(window, na.rm = TRUE)
    if(strict){
      peaks[[i]] = isTRUE(all.equal(x[[i]], window_max)) && sum(window == window_max, na.rm = TRUE) == 1
    } else {
      peaks[[i]] = isTRUE(all.equal(x[[i]], window_max))
    }
  }
  threshold = min(x, na.rm = TRUE) + ignore_threshold * diff(range(x, na.rm = TRUE))
  peaks & x > threshold
}

phase_ratios = tibble(
  phase = c("hii", "qii", "la", "lb"),
  ratio = list(
    sqrt(c(1, 3, 4, 7, 9, 12)),
    sqrt(c(2, 3, 4, 6, 8, 9) / 2),
    1:6,
    1:6
  )
)

metadata = read_csv(
  metadata_path,
  col_types = cols(
    hii = col_double(),
    qii = col_double(),
    la = col_double(),
    lb = col_double()
  ),
  show_col_types = FALSE
) %>%
  mutate(
    across(c(press, temp, ts, frac_guest), parse_number),
    ts = round(ts, 3)
  ) %>%
  select(-any_of("fnamecorr")) %>%
  drop_na(fname) %>%
  distinct() %>%
  filter(load == TRUE, use == TRUE)

profile_files = file.path(profiles_dir, metadata$fname)
missing_profiles = profile_files[!file.exists(profile_files)]
if(length(missing_profiles) > 0){
  stop("Missing SAXS profiles: ", str_c(basename(missing_profiles), collapse = ", "))
}

message("Reading ", length(profile_files), " SAXS profiles")

saxsnorm = read_saxs_profiles(profile_files) %>%
  left_join(metadata, by = "fname") %>%
  filter(between(q, q_min, q_max)) %>%
  group_by(samp, temp) %>%
  mutate(
    iq = iq - min(iq),
    iq = (9 * iq / max(iq)) + 1,
    iq = log10(iq)
  ) %>%
  ungroup()

peaks_all = saxsnorm %>%
  group_by(across(-c(q, iq, err))) %>%
  mutate(
    peak = find_peaks_local(
      iq,
      span = peak_span[[1]],
      ignore_threshold = peak_thres[[1]],
      strict = FALSE
    )
  ) %>%
  filter(peak)

peaks_bas = peaks_all %>%
  pivot_longer(
    cols = c("hii", "qii", "la", "lb"),
    names_to = "phase",
    values_to = "q_guess"
  ) %>%
  mutate(phase = factor(phase, levels = c("hii", "qii", "la", "lb"))) %>%
  filter(!is.na(q_guess)) %>%
  filter(between(q, q_guess * (1 - tol_q), q_guess * (1 + tol_q))) %>%
  group_by(across(-c(q, iq, err, q_guess, peak)), phase, .add = FALSE) %>%
  mutate(delta = abs(q - q_guess)) %>%
  filter(delta == min(delta)) %>%
  mutate(ord = 1L) %>%
  ungroup()

peaks_fit = peaks_bas %>%
  left_join(phase_ratios, by = "phase") %>%
  unnest_longer(ratio) %>%
  group_by(fname, phase) %>%
  arrange(ratio, .by_group = TRUE) %>%
  mutate(
    ord = row_number(),
    q = q[[1]] * ratio,
    q_lo = q * (1 - tol_q[[1]]),
    q_hi = q * (1 + tol_q[[1]])
  ) %>%
  ungroup() %>%
  select(fname, phase, ord, ratio, q_lo, q_hi) %>%
  inner_join(
    peaks_all,
    .,
    by = join_by(fname, between(q, q_lo, q_hi))
  ) %>%
  group_by(fname, phase, ord) %>%
  filter(iq == max(iq)) %>%
  group_by(fname, phase) %>%
  mutate(fit = list(tidyglance(lm(q ~ ratio + 0)))) %>%
  unnest(fit) %>%
  mutate(q = ratio * estimate) %>%
  ungroup() %>%
  transmute(
    fname,
    q,
    samp,
    press,
    temp,
    pdir,
    rep,
    lipid_guest,
    frac_guest,
    ts,
    phase = as.character(phase),
    ord,
    iq
  ) %>%
  arrange(fname, phase, ord)

dir.create(dirname(output_path), recursive = TRUE, showWarnings = FALSE)
write_tsv(peaks_fit, output_path)
