library(tidyverse)

metadata_path = Sys.getenv("SMK_INPUT_metadata")
profiles_dir = Sys.getenv("SMK_INPUT_profiles_dir")
osmolality_path = Sys.getenv("SMK_INPUT_osmolality")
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
    col_types = cols(q = col_double(), iq = col_double(), err = col_double()),
    id = "fname"
  ) %>%
    mutate(fname = basename(fname))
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

select_hii_first_order = function(df, tol = 0.05){
  ratios = sqrt(c(1, 3, 4, 7, 9, 12))
  candidates = df %>%
    filter(between(q, 0.08, 0.2)) %>%
    arrange(q) %>%
    pull(q) %>%
    unique()
  if(length(candidates) == 0){
    return(tibble())
  }
  fits = purrr::map_dfr(candidates, function(q1_guess){
    matches = purrr::map2_dfr(ratios, seq_along(ratios), function(ratio, ord){
      q_target = q1_guess * ratio
      window = df %>%
        filter(between(q, q_target * (1 - tol), q_target * (1 + tol)))
      if(nrow(window) == 0){
        return(tibble())
      }
      window %>%
        slice_max(iq, n = 1, with_ties = FALSE) %>%
        mutate(ratio = ratio, ord = ord, q_target = q_target)
    })
    if(nrow(matches) < 1){
      return(tibble())
    }
    fit = lm(q ~ ratio + 0, data = matches)
    estimate = unname(coef(fit)[["ratio"]])
    matches %>%
      mutate(
        q_fit = ratio * estimate,
        resid_sq = (q - q_fit)^2,
        q1_guess = q1_guess,
        q1_fit = estimate,
        n_match = n(),
        rmse = sqrt(mean(resid_sq)),
        score_iq = sum(iq)
      ) %>%
      summarize(
        q1_guess = first(q1_guess),
        q1_fit = first(q1_fit),
        n_match = first(n_match),
        rmse = first(rmse),
        score_iq = first(score_iq),
        first_peak_iq = first(iq[ord == 1]),
        first_peak_q = first(q[ord == 1])
      )
  })
  if(nrow(fits) == 0){
    return(tibble())
  }
  best = fits %>%
    arrange(desc(n_match), rmse, desc(score_iq), q1_guess) %>%
    slice(1)
  tibble(q = best$q1_fit, iq = best$first_peak_iq, q_peak = best$first_peak_q)
}

metadata = read_csv(
  metadata_path,
  col_types = cols(
    hii = col_double(),
    la = col_double(),
    lb = col_double()
  ),
  show_col_types = FALSE
) %>%
  mutate(
    across(c(press, temp, ts, frac_guest), parse_number),
    pct_peg = if_else(str_detect(buff, "PEG"), parse_number(buff), 0)
  ) %>%
  filter(load == TRUE, str_detect(remarks, "PEG")) %>%
  distinct()

profile_files = file.path(profiles_dir, metadata$fname)
missing_profiles = profile_files[!file.exists(profile_files)]
if(length(missing_profiles) > 0){
  stop("Missing SAXS profiles: ", str_c(basename(missing_profiles), collapse = ", "))
}

saxsmeta = read_saxs_profiles(profile_files) %>%
  left_join(metadata, by = "fname") %>%
  filter(between(q, 0.05, 0.5)) %>%
  group_by(samp, temp) %>%
  mutate(
    iq = iq - min(iq),
    iq = (9 * iq / max(iq)) + 1,
    iq = log10(iq)
  ) %>%
  ungroup()

peaks_osmoswell = saxsmeta %>%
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

nearest_firstorder = peaks_osmoswell %>%
  transmute(
    fname,
    samp,
    temp,
    press,
    pdir,
    rep,
    lipid_guest,
    frac_guest,
    ts,
    pct_peg,
    q,
    iq,
    q_guess = hii
  ) %>%
  filter(!is.na(q_guess)) %>%
  group_by(fname) %>%
  mutate(q_diff = abs(q - q_guess)) %>%
  filter(q_diff == min(q_diff)) %>%
  slice_max(iq, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  transmute(
    fname,
    samp,
    temp,
    press,
    pdir,
    rep,
    lipid_guest,
    frac_guest,
    ts,
    pct_peg,
    q_nearest = q,
    iq_nearest = iq
  )

harmonic_firstorder = peaks_osmoswell %>%
  group_by(
    fname,
    samp,
    temp,
    press,
    pdir,
    rep,
    lipid_guest,
    frac_guest,
    ts,
    pct_peg
  ) %>%
  group_modify(~select_hii_first_order(.x)) %>%
  ungroup() %>%
  rename(q_harm = q, iq_harm = iq)

firstorder_osmoswell = nearest_firstorder %>%
  left_join(harmonic_firstorder, by = c("fname", "samp", "temp", "press", "pdir", "rep", "lipid_guest", "frac_guest", "ts", "pct_peg")) %>%
  mutate(
    q = if_else(
      !is.na(q_harm) &
        !is.na(iq_harm) &
        (iq_harm > 1.2 * iq_nearest) &
        (abs(q_harm - q_nearest) > 0.002),
      q_harm,
      q_nearest
    )
  ) %>%
  select(names(nearest_firstorder), q)

osmopress = read_tsv(osmolality_path, show_col_types = FALSE) %>%
  mutate(
    temp_targ = 75,
    osmop = ((273.15 + temp_targ) / (273.15 + temp)) * 8.3144626E-2 * (273.15 + temp) * osmolal,
    temp = temp_targ,
    osmop = 1e6 * osmop
  ) %>%
  group_by(pct_peg) %>%
  summarise(
    osmop_sem = sd(osmop) / sqrt(n()),
    osmop = mean(osmop),
    .groups = "drop"
  )

osmopress_0 = osmopress %>%
  filter(pct_peg == 0) %>%
  transmute(osmop_0 = osmop, osmop_0_sem = osmop_sem)

osmopress = osmopress %>%
  filter(pct_peg > 0) %>%
  crossing(osmopress_0) %>%
  mutate(
    osmop = osmop - osmop_0,
    osmop_sem = sqrt(osmop_sem^2 + osmop_0_sem^2)
  ) %>%
  select(pct_peg, osmop, osmop_sem)

qvals_hii_peg = firstorder_osmoswell %>%
  filter(pdir == "up", pct_peg %in% c(0, 15, 60)) %>%
  mutate(press = 100 * round(press / 100)) %>%
  transmute(
    samp,
    q,
    temp,
    press,
    pdir,
    pct_peg,
    rep,
    lipid_guest,
    frac_guest,
    ts,
    fname
  ) %>%
  left_join(osmopress, by = "pct_peg")

dir.create(dirname(output_path), recursive = TRUE, showWarnings = FALSE)
write_tsv(qvals_hii_peg, output_path)
