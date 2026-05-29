library(here)
library(tidyverse)
library(lubridate)
library(ggplot2)
library(fANCOVA)
library(mgcv)
library(pracma)
#library(segmented)

source(here("workflow", "scripts", "r", "plot_helpers.R"))

## Helper functions
# Function to parse and timestamp WinFLR kinetics runs
# this takes the "CSV with log" export format
parse_winflr = function(fname){
  # split on first blank line
  # file is made on Windoze w/CRLF line breaks
  sections = read_file(fname) %>% 
    str_split("\r\n\r\n", n = 2) %>% 
    unlist() %>% 
    setNames(c("fluordata", "metadata"))
  
  # parse fluorescence data
  fluordata = read_csv(
    sections[["fluordata"]], 
    skip = 2, 
    col_names = c("watch_440", "intensity_440", "watch_490", "intensity_490"),
    show_col_types = FALSE
  ) %>% 
    # convert times from min to sec
    mutate(across(contains("watch"), ~.x*60)) %>% 
    # drop columns with all NAs (caused by trailing delims)
    dplyr::select(where(~!all(is.na(.x))))
  
  # parse log, get start time
  metadata = sections[["metadata"]] %>% 
    str_split("\r\n") %>% 
    unlist() %>% 
    tibble(key = .) %>% 
    separate(key, into = c("key", "val"), sep = ':', extra = "merge", fill = "right") %>% 
    mutate(
      across(everything(), trimws),
      val = ifelse(val == "", NA, val)
    )
  
  # coregister the fluorescence readings with wall time
  fluordata %>% 
    mutate(
      watch = (watch_440 + watch_490)/2,
      clock = watch + (metadata %>% 
                         filter(key == "Collection Time") %>% 
                         distinct() %>% .$val %>% 
                         parse_date_time(orders = "%m-%d-%Y %I:%M:%S %p"))
    )
}

## Temperature calibration
calfile = here("data", "raw", "hpfs", "thermalog_20250513T2028.tsv")

data_tcal = calfile %>% 
  read_tsv()

# time traces
data_tcal %>% 
  ggplot(
    aes(
      x = clock
    )
  ) +
  geom_point(aes(y = temp_int), color = "blue") +
  geom_point(aes(y = temp_act), color = "red")

# we'll call the last 5 min of every 60-min step good
data_eqbm = data_tcal %>% 
  group_by(state) %>% 
  filter(watch > min(watch) + (55*60))

# plot the cal curve data
data_eqbm %>%
  ggplot(
    aes(
      x = temp_int,
      y = temp_act
    )
  ) +
  geom_smooth(method = "lm") +
  geom_point()

# generate cal function
# note that within the range, the actual temperatures generally come out
# lower than the RTD readings bc of the lack of line loss compensation
rtd2act = function(temp_rtd){
  data_eqbm %>% 
    lm(temp_act ~ temp_int, data = .) %>%# summary()
    predict(., newdata = tibble(temp_int = temp_rtd)) %>% 
    unname()
}

# Load and collate all fluor data
files_fluor = list.files(
  here("data", "raw", "hpfs"), 
  pattern = "kinetic.*.csv", 
  recursive = TRUE,
  full.names = TRUE
)

data_gp = tibble(fname = files_fluor) %>% 
  rowwise() %>%
  mutate(data = fname %>% parse_winflr() %>% list()) %>% 
  unnest(data) %>% 
  mutate(
    samp = fname %>% dirname() %>% basename(),
    gp = (intensity_440 - intensity_490)/(intensity_440 + intensity_490)
  ) %>% 
  separate(samp, into = c("lipid", "date_start"), sep = '_')

# Load and collate all T-P logs
files_tplog = list.files(
  here("data", "raw", "hpfs"), 
  pattern = "tplog.*.tsv",
  full.names = TRUE
)

data_tp = files_tplog %>% read_tsv()

# generate interp functions for T and P
# we get a regularization warnings bc the clock resolution is 1 s
clock2temp = approxfun(data_tp$clock, rtd2act(data_tp$temp_int))
clock2tset = approxfun(data_tp$clock, data_tp$temp_set)
clock2press = approxfun(data_tp$clock, data_tp$press_act)
clock2prset = approxfun(data_tp$clock, data_tp$press_set, method = "constant", rule = 1)
clock2state = approxfun(data_tp$clock, data_tp$state, method = "constant", rule = 1)

# coregister all the data
tol_press = 1 #(1 bar)
data_gptp = data_gp %>% 
  mutate(
    temp  = clock2temp(clock),
    tset  = clock2tset(clock),
    press = clock2press(clock),
    prset = clock2prset(clock),
    state = clock2state(clock)
  ) %>% 
  separate(lipid, into = c("cclass", "bbone"), remove = FALSE) %>% 
  mutate(
    bbone = bbone %>% factor(., levels = c(
      "APG",
      "DAG",
      "AEG",
      "DEG"
    ))
  ) %>% 
  group_by(lipid, cclass, bbone) %>% 
  filter(abs(press - prset) <= tol_press) %>% 
  # remove the last state
  filter(state != max(state)) %>% 
  # keep ≤2 measurements from each state
  group_by(state, .add = TRUE) %>% 
  arrange(clock) %>% 
  filter(row_number() > n()-2) %>% 
  # actually, just the last one
  #filter(row_number() == n()) %>% 
  # determine p-sweep direction
  group_by(lipid, cclass, bbone) %>% 
  arrange(lipid, cclass, bbone, state) %>% 
  # this is specific to the sweep scheme used
  mutate(
    # label just the first one after the temp bump
    pdir = ifelse((prset == max(prset)) & (lag(tset) < tset), "dn", NA),
    pdir = ifelse((prset == min(prset)) & (prset == lag(prset)) & (state != lag(state)), "up", pdir),
    # take care of the first row
    pdir = ifelse(row_number() == 1, "dn", pdir)
  ) %>% 
  fill(pdir) %>% 
  # filter out 1-sigma outliers if there are >3 reads
  group_by(prset, tset, .add = TRUE) %>% 
  filter((n() <= 3) | (abs(gp - mean(gp)) <= sd(gp))) %>% 
  group_by(lipid, cclass, bbone)

# smoothing setup
res_temp  = 0.1
res_press = 1
stamp_hpfs = "20260410d"
dir_smooth = here("results", "figures", "scratch", "hpfs-smooth")
dir_tidy_smooth = here("data", "processed", "tidydata", "hpfs-smooth")
dir_smooth_loess_sweep = file.path(dir_smooth, "loess-sweep")
dir_tidy_loess_sweep = file.path(dir_tidy_smooth, "loess-sweep")
dir.create(dir_smooth, recursive = TRUE, showWarnings = FALSE)
dir.create(dir_tidy_smooth, recursive = TRUE, showWarnings = FALSE)
dir.create(dir_smooth_loess_sweep, recursive = TRUE, showWarnings = FALSE)
dir.create(dir_tidy_loess_sweep, recursive = TRUE, showWarnings = FALSE)
write_series_grids = FALSE
write_pslice_loess_sweep = FALSE
write_surface_slice_grids = FALSE
write_surface_contours = FALSE
write_surface_contours_grad = FALSE
write_surface_contours_bands = FALSE
write_surface_contours_phasecompare = FALSE
write_surface_contours_phasefinal = FALSE
write_surface_contours_gp05 = FALSE
write_surface_contours_oldlines = FALSE
write_surface_contours_gelfine = FALSE
write_surface_contours_gelfine_variants = FALSE
write_surface_contours_gelseries = TRUE

if(exists("hpfs_disable_plot_generation") && isTRUE(hpfs_disable_plot_generation)){
  write_series_grids = FALSE
  write_surface_slice_grids = FALSE
  write_surface_contours = FALSE
  write_surface_contours_grad = FALSE
  write_surface_contours_bands = FALSE
  write_surface_contours_phasecompare = FALSE
  write_surface_contours_phasefinal = FALSE
  write_surface_contours_gp05 = FALSE
  write_surface_contours_oldlines = FALSE
  write_surface_contours_gelfine = FALSE
  write_surface_contours_gelfine_variants = FALSE
  write_surface_contours_gelseries = FALSE
}

if(exists("hpfs_force_series_grids") && isTRUE(hpfs_force_series_grids)){
  write_series_grids = TRUE
  write_pslice_loess_sweep = FALSE
  write_surface_slice_grids = FALSE
  write_surface_contours = FALSE
  write_surface_contours_grad = FALSE
  write_surface_contours_bands = FALSE
  write_surface_contours_phasecompare = FALSE
  write_surface_contours_phasefinal = FALSE
  write_surface_contours_gp05 = FALSE
  write_surface_contours_oldlines = FALSE
  write_surface_contours_gelfine = FALSE
  write_surface_contours_gelfine_variants = FALSE
  write_surface_contours_gelseries = FALSE
}

if(exists("hpfs_force_loess_sweep") && isTRUE(hpfs_force_loess_sweep)){
  write_series_grids = FALSE
  write_pslice_loess_sweep = TRUE
  write_surface_slice_grids = FALSE
  write_surface_contours = FALSE
  write_surface_contours_grad = FALSE
  write_surface_contours_bands = FALSE
  write_surface_contours_phasecompare = FALSE
  write_surface_contours_phasefinal = FALSE
  write_surface_contours_gp05 = FALSE
  write_surface_contours_oldlines = FALSE
  write_surface_contours_gelfine = FALSE
  write_surface_contours_gelfine_variants = FALSE
  write_surface_contours_gelseries = FALSE
}

gel_series_targets = tribble(
  ~lipid,     ~gel_tset,
  "POPE-DAG",       40,
  "POPE-AEG",       40,
  "POPE-DEG",       40,
  "SOPE-DAG",       40,
  "SOPE-APG",       40,
  "POPC-DAG",        0,
  "POPC-AEG",       10
)

gel_gp_constraints = tribble(
  ~lipid,     ~gel_gp_min, ~gel_gp_max,
  "POPE-DAG",       0.00,       0.25,
  "POPE-AEG",      -0.05,       0.15,
  "POPE-DEG",      -0.20,       0.20,
  "SOPE-DAG",       0.00,       0.25,
  "SOPE-APG",      -0.30,       0.10,
  "POPC-DAG",       0.00,       0.20,
  "POPC-AEG",      -0.20,       0.10
)

# smooth from stop means with balanced up/down sweep contributions
data_gptp_stop_dir = data_gptp %>%
  ungroup() %>% 
  group_by(lipid, cclass, bbone, tset, prset, pdir) %>% 
  summarise(
    temp = mean(temp),
    press = mean(press),
    gp = mean(gp),
    intensity_440 = mean(intensity_440),
    n_dir = n(),
    .groups = "drop"
  )

data_gptp_stop = data_gptp_stop_dir %>%
  group_by(lipid, cclass, bbone, tset, prset) %>% 
  summarise(
    temp = mean(temp),
    press = mean(press),
    gp = mean(gp),
    intensity_440 = mean(intensity_440),
    n_dir_present = n(),
    n_reads = sum(n_dir),
    n_up = sum(ifelse(pdir == "up", n_dir, 0)),
    n_dn = sum(ifelse(pdir == "dn", n_dir, 0)),
    .groups = "drop"
  )

# switch these back to "loess" if you want the previous behavior
surface_method = "gam"
series_method = "gam"

# tunable smoothing parameters
span_gp_2d = 0.16
degree_gp_2d = 1
span_gp_press = 0.40
span_gp_temp = 0.60
span_gp_press_candidates = c(0.30, 0.40, 0.50, 0.65, 0.80, 1.00)
span_gp_temp_candidates = c(0.65, 0.80, 0.95, 1.10, 1.25, 1.40)
loess_aic_window = 8
k_series_press = 9
k_series_temp = 8
k_surface_press = 6
k_surface_temp = 5
m_surface_press = 3
m_surface_temp = 3
gamma_series = 0.9
gamma_surface = 1.4
max_dist_surface = 0.20

# retained for optional future local overrides, but left empty so the
# default GAM and LOESS outputs are method-pure.
series_fit_overrides = tibble(
  axis = character(),
  lipid = character(),
  prset = double(),
  method_override = character(),
  bs_override = character(),
  k_override = double(),
  gamma_override = double(),
  select_override = logical(),
  span_override = double(),
  degree_override = double()
)

resolve_series_override = function(dat, axis){
  if(!all(c("lipid", "prset") %in% colnames(dat))){
    return(NULL)
  }
  hits = series_fit_overrides %>%
    filter(
      axis == !!axis,
      lipid == dat$lipid[[1]],
      prset == dat$prset[[1]]
    )
  if(nrow(hits) == 0) return(NULL)
  hits[1, ]
}

calc_loess_aic = function(mod){
  rss = sum(residuals(mod)^2, na.rm = TRUE)
  n = mod$n
  edf = mod$enp
  if(!is.finite(rss) || rss <= 0 || !is.finite(n) || n <= 0 || !is.finite(edf)){
    return(Inf)
  }
  n * log(rss / n) + 2 * edf
}

count_series_wiggles = function(x, y){
  ord = order(x)
  dy = diff(y[ord])
  if(length(dy) < 2) return(0L)
  tol = max(abs(dy), na.rm = TRUE) * 1e-3
  sgn = sign(dy)
  sgn[abs(dy) <= tol] = 0
  sgn = sgn[sgn != 0]
  if(length(sgn) < 2) return(0L)
  sum(diff(sgn) != 0)
}

calc_series_roughness = function(y){
  y = y[is.finite(y)]
  if(length(y) < 3) return(Inf)
  dy = diff(y)
  denom = sum(abs(dy), na.rm = TRUE)
  if(!is.finite(denom) || denom <= 0) return(Inf)
  sum(abs(diff(dy)), na.rm = TRUE) / denom
}

fit_series_loess_fixed = function(dat, axis = c("press", "temp"), span, degree = 1, family = "gaussian"){
  axis = match.arg(axis)
  form = if(axis == "press") gp ~ press else gp ~ temp
  tryCatch(
    suppressWarnings(
      loess(
        form,
        data = dat,
        span = span,
        degree = degree,
        family = family,
        control = loess.control(surface = "direct")
      )
    ),
    error = function(e) NULL
  )
}

fit_series_loess_auto = function(dat, axis = c("press", "temp"), override = NULL){
  axis = match.arg(axis)
  degree_default = 1
  span_candidates = if(axis == "press"){
    span_gp_press_candidates
  } else {
    span_gp_temp_candidates
  }

  if(!is.null(override) && !is.na(override$span_override[[1]])){
    span_candidates = sort(unique(c(override$span_override[[1]], span_candidates)))
  }
  degree_use = if(!is.null(override) && !is.na(override$degree_override[[1]])) override$degree_override[[1]] else degree_default
  min_span = min(1, (degree_use + 2) / nrow(dat))
  span_candidates = span_candidates[span_candidates >= min_span]
  if(length(span_candidates) == 0){
    span_candidates = min(1, max(if(axis == "press") span_gp_press else span_gp_temp, min_span))
  }
  xvar = if(axis == "press") "press" else "temp"
  form = if(axis == "press") gp ~ press else gp ~ temp
  xseq = seq(min(dat[[xvar]]), max(dat[[xvar]]), length.out = 301)
  grid = tibble(!!xvar := xseq)

  fits = purrr::map_dfr(span_candidates, function(span_try){
    mod = tryCatch(
      suppressWarnings(
        loess(
          form,
          data = dat,
          span = span_try,
          degree = degree_use,
          control = loess.control(surface = "direct")
        )
      ),
      error = function(e) NULL
    )
    if(is.null(mod)){
      return(tibble(span = span_try, aic = Inf, wiggles = Inf, mod = list(NULL)))
    }
    pred = tryCatch(predict(mod, newdata = grid), error = function(e) rep(NA_real_, nrow(grid)))
    tibble(
      span = span_try,
      aic = calc_loess_aic(mod),
      wiggles = count_series_wiggles(xseq, pred),
      roughness = calc_series_roughness(pred),
      mod = list(mod)
    )
  })

  aic_min = min(fits$aic, na.rm = TRUE)
  fits_best = fits %>%
    filter(is.finite(aic), aic <= aic_min + loess_aic_window) %>%
    arrange(wiggles, roughness, desc(span), aic)
  if(nrow(fits_best) == 0){
    fits_best = fits %>%
      filter(is.finite(aic)) %>%
      arrange(aic, wiggles, roughness, desc(span))
  }
  fit_best = fits_best$mod[[1]]
  attr(fit_best, "selection") = fits %>%
    select(span, aic, wiggles, roughness) %>%
    arrange(aic, wiggles, roughness, desc(span))
  attr(fit_best, "selected_span") = fits_best$span[[1]]
  attr(fit_best, "selected_aic") = fits_best$aic[[1]]
  attr(fit_best, "selected_wiggles") = fits_best$wiggles[[1]]
  attr(fit_best, "selected_roughness") = fits_best$roughness[[1]]
  fit_best
}

fit_surface_model = function(dat, method = "gam"){
  if(method == "gam"){
    k_press_use = min(k_surface_press, dplyr::n_distinct(dat$press))
    k_temp_use = min(k_surface_temp, dplyr::n_distinct(dat$temp))
    fit = NULL
    for(kp in seq(k_press_use, 4, by = -1)){
      for(kt in seq(k_temp_use, 4, by = -1)){
        fit = tryCatch(
          mgcv::gam(
            gp ~ te(
              press,
              temp,
              k = c(kp, kt),
              bs = c("cr", "cr")
            ),
            data = dat,
            method = "REML",
            select = TRUE,
            gamma = gamma_surface
          ),
          error = function(e) NULL
        )
        if(!is.null(fit)) return(fit)
      }
    }
    stop("Unable to fit surface GAM")
  } else if(method == "gam_ad"){
    k_press_use = min(max(k_surface_press, 5), dplyr::n_distinct(dat$press))
    k_temp_use = min(max(k_surface_temp, 5), dplyr::n_distinct(dat$temp))
    m_press_use = min(m_surface_press, max(2, k_press_use - 2))
    m_temp_use = min(m_surface_temp, max(2, k_temp_use - 2))
    fit = NULL
    for(kp in seq(k_press_use, 5, by = -1)){
      for(kt in seq(k_temp_use, 5, by = -1)){
        mp = min(m_press_use, max(2, kp - 2))
        mt = min(m_temp_use, max(2, kt - 2))
        fit = tryCatch(
          mgcv::gam(
            gp ~ s(
              press,
              temp,
              bs = "ad",
              k = c(kp, kt),
              m = c(mp, mt),
              xt = list(bs = "cr")
            ),
            data = dat,
            method = "REML",
            gamma = gamma_surface
          ),
          error = function(e) NULL
        )
        if(!is.null(fit)) return(fit)
      }
    }
    stop("Unable to fit adaptive surface GAM")
  } else {
    loess(
      gp ~ press + temp,
      data = dat,
      span = span_gp_2d,
      degree = degree_gp_2d,
      control = loess.control(surface = "direct")
    )
  }
}

predict_surface_model = function(mod, grid, method = "gam"){
  if(method %in% c("gam", "gam_ad")){
    predict(mod, newdata = grid, type = "response")
  } else {
    predict(mod, newdata = grid)
  }
}

calc_scaled_dist = function(grid, obs){
  press_span = max(obs$press) - min(obs$press)
  temp_span = max(obs$temp) - min(obs$temp)
  press_scale = ifelse(press_span > 0, press_span, 1)
  temp_scale = ifelse(temp_span > 0, temp_span, 1)
  purrr::map_dbl(seq_len(nrow(grid)), function(i){
    min(
      sqrt(
        ((grid$press[i] - obs$press) / press_scale)^2 +
        ((grid$temp[i] - obs$temp) / temp_scale)^2
      )
    )
  })
}

diff_center_matrix = function(mat, step, margin){
  out = matrix(NA_real_, nrow = nrow(mat), ncol = ncol(mat))
  if(margin == 1){
    out[2:(nrow(mat)-1), ] = (mat[3:nrow(mat), ] - mat[1:(nrow(mat)-2), ]) / (2 * step)
    out[1, ] = (mat[2, ] - mat[1, ]) / step
    out[nrow(mat), ] = (mat[nrow(mat), ] - mat[nrow(mat)-1, ]) / step
  } else {
    out[, 2:(ncol(mat)-1)] = (mat[, 3:ncol(mat)] - mat[, 1:(ncol(mat)-2)]) / (2 * step)
    out[, 1] = (mat[, 2] - mat[, 1]) / step
    out[, ncol(mat)] = (mat[, ncol(mat)] - mat[, ncol(mat)-1]) / step
  }
  out
}

fit_series_model = function(dat, axis = c("press", "temp"), method = "gam"){
  axis = match.arg(axis)
  override = resolve_series_override(dat, axis)
  method_use = if(!is.null(override) && !is.na(override$method_override[[1]])) override$method_override[[1]] else method

  if(method_use == "gam"){
    if(axis == "press"){
      k_base = if(!is.null(override) && !is.na(override$k_override[[1]])) override$k_override[[1]] else k_series_press
      gamma_use = if(!is.null(override) && !is.na(override$gamma_override[[1]])) override$gamma_override[[1]] else gamma_series
      select_use = if(!is.null(override) && !is.na(override$select_override[[1]])) override$select_override[[1]] else TRUE
      bs_use = if(!is.null(override) && !is.na(override$bs_override[[1]])) override$bs_override[[1]] else "cr"
      k_use = min(k_base, dplyr::n_distinct(dat$press))
      for(k_try in seq(k_use, 4, by = -1)){
        fit = tryCatch(
          mgcv::gam(
            gp ~ s(press, bs = bs_use, k = k_try),
            data = dat,
            method = "REML",
            select = select_use,
            gamma = gamma_use
          ),
          error = function(e) NULL
        )
        if(!is.null(fit)) return(fit)
      }
      stop("Unable to fit pressure-series GAM")
    } else {
      k_base = if(!is.null(override) && !is.na(override$k_override[[1]])) override$k_override[[1]] else k_series_temp
      gamma_use = if(!is.null(override) && !is.na(override$gamma_override[[1]])) override$gamma_override[[1]] else gamma_series
      select_use = if(!is.null(override) && !is.na(override$select_override[[1]])) override$select_override[[1]] else TRUE
      bs_use = if(!is.null(override) && !is.na(override$bs_override[[1]])) override$bs_override[[1]] else "cr"
      k_use = min(k_base, dplyr::n_distinct(dat$temp))
      for(k_try in seq(k_use, 4, by = -1)){
        fit = tryCatch(
          mgcv::gam(
            gp ~ s(temp, bs = bs_use, k = k_try),
            data = dat,
            method = "REML",
            select = select_use,
            gamma = gamma_use
          ),
          error = function(e) NULL
        )
        if(!is.null(fit)) return(fit)
      }
      stop("Unable to fit temperature-series GAM")
    }
  } else {
    fit_series_loess_auto(dat, axis = axis, override = override)
  }
}

predict_series_model = function(mod, grid, method = "gam"){
  if(method == "gam"){
    predict(mod, newdata = grid, type = "response")
  } else {
    predict(mod, newdata = grid)
  }
}
topo_gptp_full = data_gptp_stop %>%
  group_by(lipid, cclass, bbone) %>% 
  mutate(intensity_440 = intensity_440/max(intensity_440)) %>% 
  summarise(
    across(c(tset, prset), list(min = min, max = max)),
    data_obs = tibble(press = press, temp = temp, gp = gp) %>% list(),
    mod_gp = fit_surface_model(
      tibble(press = press, temp = temp, gp = gp),
      method = surface_method
    ) %>% list()
  ) %>% 
  rowwise() %>% 
  mutate(
    grid = expand_grid(
      temp = seq(tset_min, tset_max + res_temp, res_temp),
      press = seq(prset_min, prset_max + res_press, res_press)
    ) %>% list()
  ) %>% 
  unnest(grid) %>% 
  group_by(lipid, cclass, bbone) %>% 
  mutate(
    gp = predict_surface_model(
      mod_gp[[1]],
      pick(press, temp),
      method = surface_method
    ),
    dist_obs = calc_scaled_dist(
      pick(press, temp),
      data_obs[[1]] %>% select(press, temp)
    ),
    gp = ifelse(dist_obs <= max_dist_surface, gp, NA_real_)
  )

topo_gptp = topo_gptp_full %>% 
  filter(!is.na(gp))

smooth_gptp_press = data_gptp_stop %>%
  mutate(across(c(tset, prset), list(min = min, max = max))) %>% 
  group_by(
    lipid, cclass, bbone,
    tset,
    tset_min,
    tset_max,
    prset_min,
    prset_max
  ) %>% 
  nest() %>% 
  mutate(
    mod_gp_press = purrr::map(
      data,
      ~fit_series_model(.x, axis = "press", method = series_method)
    ),
    grid = purrr::map2(
      mod_gp_press,
      data,
      ~tibble(press = seq(min(.y$press), max(.y$press) + res_press, res_press)) %>% 
        mutate(gp = predict_series_model(.x, ., method = series_method))
    )
  ) %>% 
  select(-data, -mod_gp_press) %>% 
  unnest(grid) %>% 
  filter(!is.na(gp))

smooth_gptp_temp_gam_nested = data_gptp_stop %>%
  mutate(across(c(tset, prset), list(min = min, max = max))) %>% 
  group_by(
    lipid, cclass, bbone,
    prset,
    tset_min,
    tset_max,
    prset_min,
    prset_max
  ) %>% 
  nest() %>% 
  mutate(
    mod_gp_temp = purrr::map(
      data,
      ~fit_series_model(.x, axis = "temp", method = "gam")
    ),
    grid = purrr::map2(
      mod_gp_temp,
      data,
      ~tibble(temp = seq(min(.y$temp), max(.y$temp) + res_temp, res_temp)) %>%
        mutate(gp = predict_series_model(.x, ., method = "gam"))
    )
  )

smooth_gptp_temp_gam = smooth_gptp_temp_gam_nested %>%
  select(-data, -mod_gp_temp) %>% 
  unnest(grid) %>% 
  filter(!is.na(gp))

smooth_gptp_temp_loess_nested = data_gptp_stop %>%
  mutate(across(c(tset, prset), list(min = min, max = max))) %>%
  group_by(
    lipid, cclass, bbone,
    prset,
    tset_min,
    tset_max,
    prset_min,
    prset_max
  ) %>%
  nest() %>%
  mutate(
    mod_gp_temp = purrr::map(
      data,
      ~fit_series_model(.x, axis = "temp", method = "loess")
    ),
    loess_span = purrr::map_dbl(mod_gp_temp, ~attr(.x, "selected_span")),
    loess_aic = purrr::map_dbl(mod_gp_temp, ~attr(.x, "selected_aic")),
    loess_wiggles = purrr::map_dbl(mod_gp_temp, ~attr(.x, "selected_wiggles")),
    loess_roughness = purrr::map_dbl(mod_gp_temp, ~attr(.x, "selected_roughness")),
    grid = purrr::map2(
      mod_gp_temp,
      data,
      ~tibble(temp = seq(min(.y$temp), max(.y$temp) + res_temp, res_temp)) %>%
        mutate(gp = predict_series_model(.x, ., method = "loess"))
    )
  )

smooth_gptp_temp_loess = smooth_gptp_temp_loess_nested %>%
  select(-data, -mod_gp_temp, -loess_span, -loess_aic, -loess_wiggles, -loess_roughness) %>%
  unnest(grid) %>%
  filter(!is.na(gp))

diag_pslice_series_loess = smooth_gptp_temp_loess_nested %>%
  ungroup() %>%
  transmute(
    lipid,
    cclass,
    bbone,
    prset,
    loess_span,
    loess_aic,
    loess_wiggles,
    loess_roughness
  ) %>%
  arrange(cclass, lipid, prset)

diag_pslice_series_gam = smooth_gptp_temp_gam_nested %>%
  ungroup() %>%
  transmute(
    lipid,
    cclass,
    bbone,
    prset,
    gam_aic = purrr::map_dbl(mod_gp_temp, AIC)
  ) %>%
  arrange(cclass, lipid, prset)

smooth_gptp_temp = smooth_gptp_temp_gam

build_temp_series_loess_fixed = function(span, degree = 1, family = "gaussian"){
  data_gptp_stop %>%
    mutate(across(c(tset, prset), list(min = min, max = max))) %>%
    group_by(
      lipid, cclass, bbone,
      prset,
      tset_min,
      tset_max,
      prset_min,
      prset_max
    ) %>%
    nest() %>%
    mutate(
      mod_gp_temp = purrr::map(
        data,
        ~fit_series_loess_fixed(.x, axis = "temp", span = span, degree = degree, family = family)
      ),
      grid = purrr::map2(
        mod_gp_temp,
        data,
        ~{
          if(is.null(.x)){
            return(tibble(temp = numeric(), gp = numeric()))
          }
          tibble(temp = seq(min(.y$temp), max(.y$temp) + res_temp, res_temp)) %>%
            mutate(gp = predict_series_model(.x, ., method = "loess"))
        }
      )
    ) %>%
    select(-data, -mod_gp_temp) %>%
    unnest(grid) %>%
    filter(!is.na(gp))
}

plot_pslice_series_grid = function(smooth_dat){
  smooth_dat %>%
    filter(prset %in% press_slices) %>%
    mutate(press_slice = factor(prset, levels = rev(press_slices))) %>%
    ggplot(aes(x = temp, y = gp, color = bbone)) +
    facet_grid(rows = vars(press_slice), cols = vars(cclass), scales = "free_x") +
    geom_line() +
    geom_point(
      data = data_gptp %>%
        filter(prset %in% press_slices) %>%
        mutate(press_slice = factor(prset, levels = rev(press_slices))),
      aes(shape = pdir)
    ) +
    scale_shape_manual(values = c("dn" = 25, "up" = 24)) +
    scale_color_manual(values = chroma_bbone) +
    theme_pubr() +
    theme(
      legend.position = "right",
      axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1)
    ) +
    labs(
      x = "Temperature (°C)",
      y = "Laurdan GP",
      shape = "P-sweep",
      color = "Backbone"
    )
}

grad_gptp = topo_gptp_full %>%
  group_by(lipid, cclass, bbone) %>%
  group_modify(~{
    dat = .x %>% arrange(press, temp)
    gp_mx = dat %>%
      select(press, temp, gp) %>%
      pivot_wider(names_from = temp, values_from = gp) %>%
      arrange(press)
    presses = gp_mx$press
    temps = colnames(gp_mx)[-1] %>% as.numeric()
    gp_mat = gp_mx %>% select(-press) %>% as.matrix()
    dgp_dpress = diff_center_matrix(gp_mat, res_press, margin = 1)
    dgp_dtemp = diff_center_matrix(gp_mat, res_temp, margin = 2)
    d2gp_dtemp2 = diff_center_matrix(dgp_dtemp, res_temp, margin = 2)
    press_span = max(presses) - min(presses)
    temp_span = max(temps) - min(temps)
    dgp_dpress_n = dgp_dpress * ifelse(press_span > 0, press_span, 1)
    dgp_dtemp_n = dgp_dtemp * ifelse(temp_span > 0, temp_span, 1)
    dir_drop = dgp_dtemp_n - dgp_dpress_n
    grid = expand_grid(
      press = presses,
      temp = temps
    ) %>%
      mutate(
        dgp_dpress = as.vector(dgp_dpress),
        dgp_dtemp = as.vector(dgp_dtemp),
        d2gp_dtemp2 = as.vector(d2gp_dtemp2),
        dgp_dpress_n = as.vector(dgp_dpress_n),
        dgp_dtemp_n = as.vector(dgp_dtemp_n),
        dir_drop = as.vector(dir_drop)
      )
    left_join(
      dat %>% select(press, temp, gp, dist_obs),
      grid,
      by = c("press", "temp")
    )
  }) %>%
  ungroup()

smooth_boundary_line = function(dat, press_step = 10, k_max = 10){
  dat = dat %>% distinct(press, temp) %>% arrange(press)
  n_press = dplyr::n_distinct(dat$press)
  if(n_press <= 3){
    return(dat)
  }
  k_use = min(k_max, n_press - 1)
  fit = tryCatch(
    mgcv::gam(
      temp ~ s(press, bs = "cr", k = k_use),
      data = dat,
      method = "REML"
    ),
    error = function(e) NULL
  )
  grid = tibble(
    press = seq(min(dat$press), max(dat$press), by = press_step)
  )
  if(is.null(fit)){
    stats::approx(
      x = dat$press,
      y = dat$temp,
      xout = grid$press,
      rule = 2
    ) %>%
      as_tibble() %>%
      rename(press = x, temp = y)
  } else {
    grid %>% mutate(temp = predict(fit, newdata = .))
  }
}

smooth_boundary_line_monotone = function(dat, press_step = 10, decreasing = TRUE){
  dat = dat %>% distinct(press, temp) %>% arrange(press)
  if(nrow(dat) <= 2){
    return(dat)
  }
  y_fit = if(decreasing){
    -stats::isoreg(dat$press, -dat$temp)$yf
  } else {
    stats::isoreg(dat$press, dat$temp)$yf
  }
  grid = tibble(
    press = seq(min(dat$press), max(dat$press), by = press_step)
  )
  grid %>%
    mutate(
      temp = approx(
        x = dat$press,
        y = y_fit,
        xout = press,
        rule = 2
      )$y
    )
}

keep_contiguous_run = function(dat, gap_mult = 1.25){
  dat = dat %>% distinct(press, temp) %>% arrange(press)
  if(nrow(dat) <= 1){
    return(dat)
  }
  step_ref = dat %>%
    pull(press) %>%
    diff() %>%
    .[. > 0] %>%
    min(na.rm = TRUE)
  if(!is.finite(step_ref)){
    return(dat)
  }
  dat %>%
    mutate(
      press_gap = press - lag(press, default = first(press)),
      keep_run = cumsum(press_gap > step_ref * gap_mult) == 0
    ) %>%
    filter(keep_run) %>%
    select(-press_gap, -keep_run)
}

closest_index = function(x, grid){
  if(length(grid) <= 1){
    return(rep(1L, length(x)))
  }
  idx = findInterval(x, grid)
  idx = pmax(1L, pmin(length(grid) - 1L, idx))
  idx_next = idx + 1L
  use_next = abs(x - grid[idx]) > abs(x - grid[idx_next])
  idx + as.integer(use_next)
}

score_gradient_stat = function(x, method = "median"){
  x = x[is.finite(x)]
  if(length(x) == 0){
    return(NA_real_)
  }
  if(method == "median"){
    return(stats::median(x, na.rm = TRUE))
  }
  if(method == "mean"){
    return(mean(x, na.rm = TRUE))
  }
  if(method == "max"){
    return(max(x, na.rm = TRUE))
  }
  stop(str_glue("Unknown gradient summary method: {method}"))
}

choose_gel_level = function(dat, oldline = NULL, level_step = 0.01, level_min = 0.1, level_max = Inf, edge_temp = 2, edge_press = 25, min_points = 12, grad_method = "median"){
  dat = dat %>% arrange(press, temp)
  gp_mx = dat %>%
    select(press, temp, gp) %>%
    pivot_wider(names_from = temp, values_from = gp) %>%
    arrange(press)
  grad_mx = dat %>%
    mutate(grad_mag = sqrt(dgp_dpress_n^2 + dgp_dtemp_n^2)) %>%
    select(press, temp, grad_mag) %>%
    pivot_wider(names_from = temp, values_from = grad_mag) %>%
    arrange(press)
  presses = gp_mx$press
  temps = colnames(gp_mx)[-1] %>% as.numeric()
  gp_mat = gp_mx %>% select(-press) %>% as.matrix()
  grad_mat = grad_mx %>% select(-press) %>% as.matrix()
  level_hi = min(
    floor(max(gp_mat, na.rm = TRUE) / level_step) * level_step,
    floor(level_max / level_step) * level_step
  )
  level_lo = max(level_min, ceiling(min(gp_mat, na.rm = TRUE) / level_step) * level_step)
  if(!is.finite(level_hi) || level_hi < level_lo){
    return(tibble(level = numeric(), score = numeric(), span_press = numeric(), level_min = numeric()))
  }
  levels = seq(level_hi, level_lo, by = -level_step)
  if(!is.null(oldline) && nrow(oldline) > 1){
    gp_old = gp_mat[cbind(
      closest_index(oldline$press, presses),
      closest_index(oldline$temp, temps)
    )]
    level_ref = round(median(gp_old, na.rm = TRUE) / level_step) * level_step
    level_ref = max(level_min, min(level_hi, level_ref))
  } else {
    level_ref = NA_real_
  }
  cls = contourLines(x = temps, y = presses, z = t(gp_mat), levels = levels)
  if(length(cls) == 0){
    return(tibble(level = numeric(), score = numeric(), span_press = numeric(), level_min = numeric()))
  }
  contour_pts = purrr::imap_dfr(
    cls,
    ~{
      tibble(
        segment = .y,
        level = .x$level,
        point_id = seq_along(.x$x),
        temp = .x$x,
        press = .x$y
      )
    }
  ) %>%
    mutate(
      idx_temp = closest_index(temp, temps),
      idx_press = closest_index(press, presses),
      grad_mag = grad_mat[cbind(idx_press, idx_temp)],
      interior = (temp > min(temps) + edge_temp) &
        (temp < max(temps) - edge_temp) &
        (press > min(presses) + edge_press) &
        (press < max(presses) - edge_press)
    )
  contour_segments = contour_pts %>%
    group_by(level, segment) %>%
    summarise(
      n_valid = sum(interior, na.rm = TRUE),
      grad_stat = score_gradient_stat(grad_mag[interior], method = grad_method),
      top_touch = max(press, na.rm = TRUE) >= max(presses) - res_press,
      left_touch = min(temp, na.rm = TRUE) <= min(temps) + res_temp,
      bottom_touch = min(press, na.rm = TRUE) <= min(presses) + res_press,
      span_press = diff(range(press)),
      span_temp = diff(range(temp)),
      .groups = "drop"
    ) %>%
    mutate(side_touch = left_touch | bottom_touch) %>%
    filter(
      n_valid >= min_points,
      is.finite(grad_stat),
      span_press >= 0.05 * diff(range(presses))
    )
  if(nrow(contour_segments) == 0){
    return(tibble(level = numeric(), score = numeric(), span_press = numeric(), level_min = numeric()))
  }
  if(!is.null(oldline) && nrow(oldline) > 1){
    contour_mismatch = contour_pts %>%
      semi_join(contour_segments, by = c("level", "segment")) %>%
      group_by(level, segment) %>%
      group_modify(~{
        seg_line = .x %>%
          arrange(press, temp) %>%
          group_by(press) %>%
          summarise(temp = mean(temp), .groups = "drop")
        if(nrow(seg_line) < 2){
          return(tibble(mismatch = Inf))
        }
        temp_pred = approx(x = seg_line$press, y = seg_line$temp, xout = oldline$press, rule = 2)$y
        tibble(mismatch = mean(abs(temp_pred - oldline$temp), na.rm = TRUE))
      }) %>%
      ungroup()
    contour_segments = contour_segments %>%
      left_join(contour_mismatch, by = c("level", "segment"))
    contour_segments = contour_segments %>%
      filter(is.finite(mismatch))
  } else {
    contour_segments = contour_segments %>%
      mutate(mismatch = 0)
  }
  if(nrow(contour_segments) == 0){
    return(tibble(level = numeric(), score = numeric(), span_press = numeric(), level_min = numeric()))
  }
  level_curve = contour_segments %>%
    group_by(level) %>%
    arrange(mismatch, desc(span_press), .by_group = TRUE) %>%
    slice_head(n = 1) %>%
    ungroup() %>%
    arrange(desc(level))
  k_med = min(5L, nrow(level_curve))
  if(k_med %% 2 == 0){
    k_med = max(1L, k_med - 1L)
  }
  level_curve = level_curve %>%
    mutate(
      score_smooth = if(n() >= 3 && k_med >= 3) stats::runmed(grad_stat, k = k_med, endrule = "median") else grad_stat,
      prev_score = lag(score_smooth, default = -Inf),
      next_score = lead(score_smooth, default = -Inf),
      robust_cut = stats::quantile(score_smooth, probs = 0.75, na.rm = TRUE),
      is_peak = (score_smooth >= prev_score) & (score_smooth > next_score) & (score_smooth >= robust_cut)
    )
  chosen = level_curve %>%
    filter(is_peak) %>%
    slice_head(n = 1)
  if(nrow(chosen) == 0){
    chosen = level_curve %>%
      arrange(desc(score_smooth), mismatch, desc(span_press), desc(level)) %>%
      slice_head(n = 1)
  }
  chosen %>%
    transmute(level, score = score_smooth, span_press, level_min = level_min)
}

choose_gel_level_relaxed = function(dat, oldline = NULL, floors = c(0.1, 0.05, 0.02, 0.01), ...){
  last_fit = tibble(level = numeric(), score = numeric(), span_press = numeric(), level_min = numeric())
  for(floor_now in floors){
    fit = choose_gel_level(dat, oldline = oldline, level_min = floor_now, ...)
    if(nrow(fit) == 0){
      next
    }
    last_fit = fit
    if(fit$level[[1]] > floor_now + 1e-9){
      return(fit)
    }
  }
  last_fit
}

extract_contour_path = function(dat, level, oldline = NULL){
  dat = dat %>% arrange(press, temp)
  gp_mx = dat %>%
    select(press, temp, gp) %>%
    pivot_wider(names_from = temp, values_from = gp) %>%
    arrange(press)
  presses = gp_mx$press
  temps = colnames(gp_mx)[-1] %>% as.numeric()
  gp_mat = gp_mx %>% select(-press) %>% as.matrix()
  cls = contourLines(x = temps, y = presses, z = t(gp_mat), levels = level)
  if(length(cls) == 0){
    return(tibble())
  }
  contour_pts = purrr::imap_dfr(
    cls,
    ~tibble(
      segment = .y,
      point_id = seq_along(.x$x),
      temp = .x$x,
      press = .x$y
    )
  )
  contour_segments = contour_pts %>%
    group_by(segment) %>%
    summarise(
      span_press = diff(range(press)),
      span_temp = diff(range(temp)),
      .groups = "drop"
    )
  if(!is.null(oldline) && nrow(oldline) > 1){
    contour_mismatch = contour_pts %>%
      group_by(segment) %>%
      group_modify(~{
        seg_line = .x %>%
          arrange(press, temp) %>%
          group_by(press) %>%
          summarise(temp = mean(temp), .groups = "drop")
        if(nrow(seg_line) < 2){
          return(tibble(mismatch = Inf))
        }
        temp_pred = approx(x = seg_line$press, y = seg_line$temp, xout = oldline$press, rule = 2)$y
        tibble(mismatch = mean(abs(temp_pred - oldline$temp), na.rm = TRUE))
      }) %>%
      ungroup()
    contour_segments = contour_segments %>%
      left_join(contour_mismatch, by = "segment") %>%
      arrange(mismatch, desc(span_press), desc(span_temp))
  } else {
    contour_segments = contour_segments %>%
      arrange(desc(span_press), desc(span_temp))
  }
  chosen = contour_segments %>% slice_head(n = 1)
  contour_pts %>%
    semi_join(chosen, by = "segment") %>%
    arrange(point_id)
}

choose_gel_level_local = function(dat, oldline, level_step = 0.01, level_min = 0.1, level_window = 0.06, band_halfwidth = 0.03){
  dat = dat %>% arrange(press, temp)
  gp_mx = dat %>%
    select(press, temp, gp) %>%
    pivot_wider(names_from = temp, values_from = gp) %>%
    arrange(press)
  grad_mx = dat %>%
    mutate(grad_mag = sqrt(dgp_dpress_n^2 + dgp_dtemp_n^2)) %>%
    select(press, temp, grad_mag) %>%
    pivot_wider(names_from = temp, values_from = grad_mag) %>%
    arrange(press)
  presses = gp_mx$press
  temps = colnames(gp_mx)[-1] %>% as.numeric()
  gp_mat = gp_mx %>% select(-press) %>% as.matrix()
  grad_mat = grad_mx %>% select(-press) %>% as.matrix()
  level_hi = floor(max(gp_mat, na.rm = TRUE) / level_step) * level_step
  gp_old = gp_mat[cbind(
    closest_index(oldline$press, presses),
    closest_index(oldline$temp, temps)
  )]
  grad_old = grad_mat[cbind(
    closest_index(oldline$press, presses),
    closest_index(oldline$temp, temps)
  )]
  level_ref = round(median(gp_old, na.rm = TRUE) / level_step) * level_step
  level_ref = max(level_min, min(level_hi, level_ref))
  candidate_levels = seq(
    max(level_min, level_ref - level_window),
    min(level_hi, level_ref + level_window),
    by = level_step
  )
  if(length(candidate_levels) == 0){
    candidate_levels = level_ref
  }
  level_scores = tibble(level = candidate_levels) %>%
    mutate(
      n_match = purrr::map_int(level, ~sum(abs(gp_old - .x) <= band_halfwidth, na.rm = TRUE)),
      grad_stat = purrr::map_dbl(level, ~median(grad_old[abs(gp_old - .x) <= band_halfwidth], na.rm = TRUE))
    ) %>%
    filter(is.finite(grad_stat)) %>%
    arrange(desc(n_match), desc(grad_stat), abs(level - level_ref))
  if(nrow(level_scores) == 0){
    return(tibble(gel_level = level_ref, gel_score = median(grad_old, na.rm = TRUE)))
  }
  level_scores %>%
    slice_head(n = 1) %>%
    transmute(gel_level = level, gel_score = grad_stat)
}

phase_pressures = sort(unique(data_gptp$prset))
grad_phase = grad_gptp %>%
  filter(!is.na(gp), press %in% phase_pressures) %>%
  group_by(lipid, cclass, bbone, press) %>%
  mutate(
    temp_min = min(temp),
    temp_max = max(temp),
    slope_prev = lag(dgp_dtemp),
    slope_next = lead(dgp_dtemp),
    gp_prev = lag(gp),
    gp_next = lead(gp)
  ) %>%
  ungroup()

old_gel_break = 0
gel_old_raw = topo_gptp %>%
  filter(press %in% phase_pressures) %>%
  group_by(lipid, cclass, bbone, press) %>%
  mutate(gel_old_score = abs(gp - old_gel_break)) %>%
  filter(gel_old_score == min(gel_old_score, na.rm = TRUE)) %>%
  slice_head(n = 1) %>%
  ungroup()

gel_grad_raw = grad_phase %>%
  filter(
    temp > temp_min + 2,
    temp < temp_max - 2,
    !is.na(dir_drop)
  ) %>%
  group_by(lipid, cclass, bbone, press) %>%
  arrange(temp, .by_group = TRUE) %>%
  mutate(
    ddir_prev = lag(dir_drop),
    ddir_next = lead(dir_drop),
    is_first_local_min = !is.na(ddir_prev) & !is.na(ddir_next) &
      (dir_drop <= ddir_prev) & (dir_drop < ddir_next) & (dir_drop < 0)
  ) %>%
  filter(if(any(is_first_local_min, na.rm = TRUE)) is_first_local_min else dir_drop == min(dir_drop, na.rm = TRUE)) %>%
  slice_head(n = 1) %>%
  group_by(lipid, cclass, bbone) %>%
  group_modify(~keep_contiguous_run(.x)) %>%
  ungroup()

gel_line = gel_grad_raw %>%
  group_by(lipid, cclass, bbone) %>%
  group_modify(~smooth_boundary_line_monotone(.x %>% select(press, temp), press_step = 10, decreasing = TRUE)) %>%
  ungroup()

gel_old_line = gel_old_raw %>%
  group_by(lipid, cclass, bbone) %>%
  group_modify(~smooth_boundary_line(.x %>% select(press, temp), press_step = 10, k_max = 6)) %>%
  ungroup()

diff_center_vec = function(y, x){
  out = rep(NA_real_, length(y))
  if(length(y) < 2){
    return(out)
  }
  out[1] = (y[2] - y[1]) / (x[2] - x[1])
  out[length(y)] = (y[length(y)] - y[length(y) - 1]) / (x[length(x)] - x[length(x) - 1])
  if(length(y) > 2){
    idx = 2:(length(y) - 1)
    out[idx] = (y[idx + 1] - y[idx - 1]) / (x[idx + 1] - x[idx - 1])
  }
  out
}

find_series_inflection = function(dat){
  dat = dat %>%
    distinct(press, gp) %>%
    arrange(press)
  if(nrow(dat) < 5){
    return(tibble(press = NA_real_, gp = NA_real_, dgp_dpress = NA_real_, d2gp_dpress2 = NA_real_, method = "too_few_points"))
  }
  dat = dat %>%
    mutate(
      dgp_dpress = diff_center_vec(gp, press),
      d2gp_dpress2 = diff_center_vec(dgp_dpress, press)
    )
  idx_cross = which(
    is.finite(dat$d2gp_dpress2[-nrow(dat)]) &
      is.finite(dat$d2gp_dpress2[-1]) &
      (dat$d2gp_dpress2[-nrow(dat)] == 0 |
         dat$d2gp_dpress2[-nrow(dat)] * dat$d2gp_dpress2[-1] < 0)
  )
  if(length(idx_cross) == 0){
    fallback = dat %>%
      filter(is.finite(dgp_dpress)) %>%
      slice_max(dgp_dpress, n = 1, with_ties = FALSE)
    return(fallback %>%
      transmute(press, gp, dgp_dpress, d2gp_dpress2, method = "max_slope_fallback"))
  }
  candidates = purrr::map_dfr(idx_cross, function(i){
    denom = dat$d2gp_dpress2[i + 1] - dat$d2gp_dpress2[i]
    frac = ifelse(is.finite(denom) && abs(denom) > .Machine$double.eps, -dat$d2gp_dpress2[i] / denom, 0)
    frac = max(0, min(1, frac))
    tibble(
      press = dat$press[i] + frac * (dat$press[i + 1] - dat$press[i]),
      gp = dat$gp[i] + frac * (dat$gp[i + 1] - dat$gp[i]),
      dgp_dpress = dat$dgp_dpress[i] + frac * (dat$dgp_dpress[i + 1] - dat$dgp_dpress[i]),
      d2gp_dpress2 = 0,
      method = "inflection"
    )
  })
  candidates %>%
    filter(is.finite(dgp_dpress)) %>%
    slice_max(dgp_dpress, n = 1, with_ties = FALSE)
}

gel_series_levels = smooth_gptp_press %>%
  inner_join(gel_series_targets, by = "lipid") %>%
  filter(tset == gel_tset) %>%
  group_by(lipid, cclass, bbone, gel_tset) %>%
  group_modify(~find_series_inflection(.x)) %>%
  ungroup() %>%
  rename(gel_level = gp, gel_press = press)

gel_series_line = topo_gptp_full %>%
  group_by(lipid, cclass, bbone) %>%
  group_modify(~{
    level_row = gel_series_levels %>%
      semi_join(.y, by = c("lipid", "cclass", "bbone"))
    oldline = gel_old_line %>%
      semi_join(.y, by = c("lipid", "cclass", "bbone"))
    if(nrow(level_row) == 0 || !is.finite(level_row$gel_level[[1]])){
      return(tibble())
    }
    extract_contour_path(.x, level = level_row$gel_level[[1]], oldline = oldline) %>%
      mutate(gel_level = level_row$gel_level[[1]])
  }) %>%
  ungroup()

build_gel_variant = function(grad_method = "median"){
  gel_level_tbl = grad_gptp %>%
    group_by(lipid, cclass, bbone) %>%
    group_modify(~{
      oldline = gel_old_line %>%
        semi_join(.y, by = c("lipid", "cclass", "bbone"))
      if(nrow(oldline) == 0){
        return(tibble(gel_level = NA_real_, gel_level_floor = NA_real_, gel_score = NA_real_))
      }
      constraint = gel_gp_constraints %>%
        semi_join(.y, by = "lipid")
      if(nrow(constraint) == 0){
        constraint = tibble(gel_gp_min = 0.01, gel_gp_max = Inf)
      }
      scored = choose_gel_level(
        .x,
        oldline = oldline,
        level_step = 0.01,
        level_min = constraint$gel_gp_min[[1]],
        level_max = constraint$gel_gp_max[[1]],
        edge_temp = 2,
        edge_press = 25,
        min_points = 12,
        grad_method = grad_method
      )
      if(nrow(scored) == 0){
        return(tibble(gel_level = NA_real_, gel_level_floor = NA_real_, gel_score = NA_real_))
      }
      scored %>%
        transmute(gel_level = level, gel_level_floor = level_min, gel_score = score)
    }) %>%
    ungroup() %>%
    filter(!is.na(gel_level))

  gel_line = topo_gptp_full %>%
    group_by(lipid, cclass, bbone) %>%
    group_modify(~{
      level_row = gel_level_tbl %>%
        semi_join(.y, by = c("lipid", "cclass", "bbone"))
      oldline = gel_old_line %>%
        semi_join(.y, by = c("lipid", "cclass", "bbone"))
      if(nrow(level_row) == 0){
        return(tibble())
      }
      extract_contour_path(.x, level = level_row$gel_level[[1]], oldline = oldline) %>%
        mutate(gel_level = level_row$gel_level[[1]])
    }) %>%
    ungroup()

  list(
    levels = gel_level_tbl,
    line = gel_line
  )
}

if(write_surface_contours_gelfine || write_surface_contours_gelfine_variants){
  gel_variant_median = build_gel_variant("median")
  gel_level_tbl = gel_variant_median$levels
  gel_fine_line = gel_variant_median$line

  gel_variant_mean = build_gel_variant("mean")
  gel_variant_max = build_gel_variant("max")
} else {
  gel_variant_median = list(levels = tibble(), line = tibble())
  gel_level_tbl = tibble()
  gel_fine_line = tibble()
  gel_variant_mean = list(levels = tibble(), line = tibble())
  gel_variant_max = list(levels = tibble(), line = tibble())
}

invers_old_raw = topo_gptp %>%
  filter(press %in% phase_pressures) %>%
  group_by(lipid, cclass, bbone, press) %>%
  filter((gp == min(gp, na.rm = TRUE)) & (temp < max(temp) - 2)) %>%
  slice_head(n = 1) %>%
  ungroup()

invers_old_line = invers_old_raw %>%
  group_by(lipid, cclass, bbone) %>%
  group_modify(~smooth_boundary_line(.x %>% select(press, temp), press_step = 10, k_max = 6)) %>%
  ungroup()

## SLICE GRIDS across all collected pressure and temperature stops
temp_slices = sort(unique(data_gptp$tset))
press_slices = sort(unique(data_gptp$prset))
panel_width = 3
panel_height = 2
grid_width = n_distinct(data_gptp$cclass) * panel_width + 1
temp_grid_height = length(temp_slices) * panel_height + 1
press_grid_height = length(press_slices) * panel_height + 1

if(write_surface_slice_grids){
  plot_pslice_surface = topo_gptp %>% 
    filter(press %in% press_slices) %>% 
    mutate(press_slice = factor(press, levels = rev(press_slices))) %>% 
    ggplot(aes(x = temp, y = gp, color = bbone)) +
    facet_grid(rows = vars(press_slice), cols = vars(cclass), scales = "free_x") +
    geom_line() +
    geom_point(
      data = data_gptp %>% 
        filter(prset %in% press_slices) %>% 
        mutate(press_slice = factor(prset, levels = rev(press_slices))),
      aes(shape = pdir)
    ) +
    scale_shape_manual(values = c("dn" = 25, "up" = 24)) +
    scale_color_manual(values = chroma_bbone) +
    theme_pubr() +
    theme(
      legend.position = "right",
      axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1)
    ) +
    labs(
      x = "Temperature (°C)",
      y = "Laurdan GP",
      shape = "P-sweep",
      color = "Backbone"
    )
  ggsave(
    file.path(dir_smooth, str_glue("pslice_grid_surface_{surface_method}_{stamp_hpfs}.pdf")),
    plot_pslice_surface,
    width = grid_width,
    height = press_grid_height
  )

  plot_tslice_surface = topo_gptp %>% 
    filter(temp %in% temp_slices) %>% 
    mutate(temp_slice = factor(temp, levels = rev(temp_slices))) %>% 
    ggplot(aes(x = press, y = gp, color = bbone)) +
    facet_grid(rows = vars(temp_slice), cols = vars(cclass), scales = "free_x") +
    geom_line() +
    geom_point(
      data = data_gptp %>% 
        filter(tset %in% temp_slices) %>% 
        mutate(temp_slice = factor(tset, levels = rev(temp_slices))),
      aes(shape = pdir)
    ) +
    scale_shape_manual(values = c("dn" = 25, "up" = 24)) +
    scale_color_manual(values = chroma_bbone) +
    theme_pubr() +
    theme(
      legend.position = "right",
      axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1)
    ) +
    labs(
      x = "Pressure (bar)",
      y = "Laurdan GP",
      shape = "P-sweep",
      color = "Backbone"
    )
  ggsave(
    file.path(dir_smooth, str_glue("tslice_grid_surface_{surface_method}_{stamp_hpfs}.pdf")),
    plot_tslice_surface,
    width = grid_width,
    height = temp_grid_height
  )
}

if(write_series_grids){
  readr::write_tsv(
    diag_pslice_series_gam,
    file.path(dir_tidy_smooth, str_glue("pslice_grid_series_gam_aic_{stamp_hpfs}.tsv"))
  )
  readr::write_tsv(
    diag_pslice_series_loess,
    file.path(dir_tidy_smooth, str_glue("pslice_grid_series_loess_aic_{stamp_hpfs}.tsv"))
  )

  plot_pslice_series_gam = plot_pslice_series_grid(smooth_gptp_temp_gam)
  ggsave(
    file.path(dir_smooth, str_glue("pslice_grid_series_gam_{stamp_hpfs}.pdf")),
    plot_pslice_series_gam,
    width = grid_width,
    height = press_grid_height
  )

  plot_pslice_series_loess = plot_pslice_series_grid(smooth_gptp_temp_loess)
  ggsave(
    file.path(dir_smooth, str_glue("pslice_grid_series_loess_{stamp_hpfs}.pdf")),
    plot_pslice_series_loess,
    width = grid_width,
    height = press_grid_height
  )

  plot_tslice_series = smooth_gptp_press %>% 
    filter(tset %in% temp_slices) %>% 
    mutate(temp_slice = factor(tset, levels = rev(temp_slices))) %>% 
    ggplot(aes(x = press, y = gp, color = bbone)) +
    facet_grid(rows = vars(temp_slice), cols = vars(cclass), scales = "free_x") +
    geom_line() +
    geom_point(
      data = data_gptp %>% 
        filter(tset %in% temp_slices) %>% 
        mutate(temp_slice = factor(tset, levels = rev(temp_slices))),
      aes(shape = pdir)
    ) +
    scale_shape_manual(values = c("dn" = 25, "up" = 24)) +
    scale_color_manual(values = chroma_bbone) +
    theme_pubr() +
    theme(
      legend.position = "right",
      axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1)
    ) +
    labs(
      x = "Pressure (bar)",
      y = "Laurdan GP",
      shape = "P-sweep",
      color = "Backbone"
    )
  ggsave(
    file.path(dir_smooth, str_glue("tslice_grid_series_{series_method}_{stamp_hpfs}.pdf")),
    plot_tslice_series,
    width = grid_width,
    height = temp_grid_height
  )
}

if(write_pslice_loess_sweep){
  loess_sweep_specs = expand_grid(
    span = seq(0.75, 1.10, 0.05),
    degree = 2
  ) %>%
    mutate(
      family = "gaussian",
      sweep_id = str_glue("span{str_replace(format(span, nsmall = 2), '\\\\.', 'p')}_deg{degree}")
    )

  readr::write_tsv(
    loess_sweep_specs,
    file.path(dir_tidy_loess_sweep, str_glue("pslice_loess_sweep_index_{stamp_hpfs}.tsv"))
  )

  purrr::pwalk(
    loess_sweep_specs,
    function(span, degree, family, sweep_id){
      smooth_dat = build_temp_series_loess_fixed(span = span, degree = degree, family = family)
      plot_dat = plot_pslice_series_grid(smooth_dat) +
        labs(
          subtitle = str_glue("LOESS sweep: span = {span}, degree = {degree}")
        )
      ggsave(
        file.path(dir_smooth_loess_sweep, str_glue("pslice_grid_series_loess_{sweep_id}_{stamp_hpfs}.pdf")),
        plot_dat,
        width = grid_width,
        height = press_grid_height
      )
    }
  )
}

## GRID PLOT
if(write_surface_contours){
  thres_gel = 0
  topo_gptp %>% 
    ggplot(
      aes(
        x = temp,
        y = press,
        z = gp
      )
    ) +
    facet_grid(cols = vars(cclass), rows = vars(bbone), scales = "free_x") +
    geom_contour_filled(aes(fill = stat(level_mid)), alpha = 0.6) +
    geom_contour(
      aes(color = ..level.. >= thres_gel)
    ) +
    geom_path(data = invers, color = chroma_phase[["hii"]]) +
    geom_point(data = data_gptp, shape = 1, size = 0.3, alpha = 0.3) +
    scale_fill_distiller(palette = "YlGnBu", direction = 1) +
    scale_color_manual(values = c("black", "red")) +
    theme_tiny() +
    theme(
      legend.position = c(0.35, 0.875),
      legend.direction = "horizontal"
    ) +
    labs(
      x = "Temperature (°C)",
      y = "Pressure (bar)",
      fill = str_glue("C-laurdan GP surface\n{surface_method}"),
      color = str_glue("Gel (GP ≥ {thres_gel})")
    )
  ggsave(
    file.path(dir_smooth, str_glue("contours_gp_surface_{surface_method}_{stamp_hpfs}.pdf")),
    width = 6,
    height = 4
  )
}

if(write_surface_contours_grad){
  topo_gptp %>%
    ggplot(
      aes(
        x = temp,
        y = press,
        z = gp
      )
    ) +
    facet_grid(cols = vars(cclass), rows = vars(bbone), scales = "free_x") +
    geom_contour_filled(aes(fill = after_stat(level_mid)), bins = 12, alpha = 0.85) +
    geom_path(data = gel_line, color = chroma_phase[["lb"]], linewidth = 0.7) +
    geom_path(data = invers_line, color = chroma_phase[["hii"]], linewidth = 0.7) +
    geom_point(data = data_gptp, shape = 1, size = 0.25, alpha = 0.25, color = "black") +
    scale_fill_distiller(palette = "Greys", direction = 1) +
    theme_tiny() +
    theme(
      legend.position = c(0.35, 0.875),
      legend.direction = "horizontal"
    ) +
    labs(
      x = "Temperature (°C)",
      y = "Pressure (bar)",
      fill = str_glue("C-laurdan GP surface\n{surface_method}")
    )
  ggsave(
    file.path(dir_smooth, str_glue("contours_gp_gradphase_{surface_method}_{stamp_hpfs}.pdf")),
    width = 6,
    height = 4
  )
}

if(write_surface_contours_bands){
  plot_contour_bands = topo_gptp %>%
    ggplot(
      aes(
        x = temp,
        y = press,
        z = gp
      )
    ) +
    facet_grid(cols = vars(cclass), rows = vars(bbone), scales = "free_x") +
    geom_contour_filled(aes(fill = after_stat(level_mid)), bins = 12, alpha = 0.9) +
    geom_point(data = data_gptp, shape = 1, size = 0.2, alpha = 0.2, color = "black") +
    scale_fill_distiller(palette = "Greys", direction = 1) +
    theme_tiny() +
    theme(
      legend.position.inside = c(0.35, 0.875),
      legend.direction = "horizontal"
    ) +
    labs(
      x = "Temperature (°C)",
      y = "Pressure (bar)",
      fill = "C-laurdan GP"
    )
  ggsave(
    file.path(dir_smooth, str_glue("contours_gp_bands_{surface_method}_{stamp_hpfs}.pdf")),
    plot_contour_bands,
    width = 6,
    height = 4
  )
}

if(write_surface_contours_gp05){
  plot_contour_gp05 = topo_gptp %>%
    ggplot(
      aes(
        x = temp,
        y = press,
        z = gp
      )
    ) +
    facet_grid(cols = vars(cclass), rows = vars(bbone), scales = "free_x") +
    geom_contour_filled(aes(fill = after_stat(level_mid)), bins = 12, alpha = 0.9) +
    geom_contour(
      breaks = 0.5,
      color = "#1f5aa6",
      linewidth = 0.9
    ) +
    geom_point(data = data_gptp, shape = 1, size = 0.2, alpha = 0.2, color = "black") +
    scale_fill_distiller(palette = "Greys", direction = 1) +
    theme_tiny() +
    theme(
      legend.position.inside = c(0.35, 0.875),
      legend.direction = "horizontal"
    ) +
    labs(
      x = "Temperature (°C)",
      y = "Pressure (bar)",
      fill = "C-laurdan GP"
    )
  ggsave(
    file.path(dir_smooth, str_glue("contours_gp_gel05_{surface_method}_{stamp_hpfs}.pdf")),
    plot_contour_gp05,
    width = 6,
    height = 4
  )
}

if(write_surface_contours_oldlines){
  phase_line_width = 1.05
  plot_contour_oldlines = topo_gptp %>%
    ggplot(
      aes(
        x = temp,
        y = press,
        z = gp
      )
    ) +
    facet_grid(cols = vars(cclass), rows = vars(bbone), scales = "free_x") +
    geom_contour_filled(aes(fill = after_stat(level_mid)), bins = 12, alpha = 0.9) +
    geom_path(
      data = gel_old_line,
      aes(x = temp, y = press),
      inherit.aes = FALSE,
      color = chroma_phase[["lb"]],
      linewidth = phase_line_width
    ) +
    geom_path(
      data = invers_old_line,
      aes(x = temp, y = press),
      inherit.aes = FALSE,
      color = chroma_phase[["hii"]],
      linewidth = phase_line_width
    ) +
    geom_point(data = data_gptp, shape = 1, size = 0.2, alpha = 0.2, color = "black") +
    scale_fill_distiller(palette = "Greys", direction = 1) +
    theme_tiny() +
    theme(
      legend.position = c(0.35, 0.875),
      legend.direction = "horizontal"
    ) +
    labs(
      x = "Temperature (°C)",
      y = "Pressure (bar)",
      fill = "C-laurdan GP"
    )
  ggsave(
    file.path(dir_smooth, str_glue("contours_gp_oldlines_{surface_method}_{stamp_hpfs}.pdf")),
    plot_contour_oldlines,
    width = 6,
    height = 4
  )
}

if(write_surface_contours_gelfine){
  phase_line_width = 1.05
  plot_contour_gelfine = topo_gptp %>%
    ggplot(
      aes(
        x = temp,
        y = press,
        z = gp
      )
    ) +
    facet_grid(cols = vars(cclass), rows = vars(bbone), scales = "free_x") +
    geom_contour_filled(aes(fill = after_stat(level_mid)), bins = 12, alpha = 0.9) +
    geom_path(
      data = gel_fine_line,
      aes(x = temp, y = press),
      inherit.aes = FALSE,
      color = chroma_phase[["lb"]],
      linewidth = phase_line_width
    ) +
    geom_path(
      data = invers_old_line,
      aes(x = temp, y = press),
      inherit.aes = FALSE,
      color = chroma_phase[["hii"]],
      linewidth = phase_line_width
    ) +
    geom_point(data = data_gptp, shape = 1, size = 0.2, alpha = 0.2, color = "black") +
    scale_fill_distiller(palette = "Greys", direction = 1) +
    theme_tiny() +
    theme(
      legend.position = c(0.35, 0.875),
      legend.direction = "horizontal"
    ) +
    labs(
      x = "Temperature (°C)",
      y = "Pressure (bar)",
      fill = "C-laurdan GP"
    )
  ggsave(
    file.path(dir_smooth, str_glue("contours_gp_gelfine_{surface_method}_{stamp_hpfs}.pdf")),
    plot_contour_gelfine,
    width = 6,
    height = 4
  )
}

make_plot_contour_gelfine = function(gel_line, phase_line_width = 1.05, phase_under_width = 1.65){
  topo_gptp %>%
    ggplot(
      aes(
        x = temp,
        y = press,
        z = gp
      )
    ) +
    facet_grid(cols = vars(cclass), rows = vars(bbone), scales = "free_x") +
    geom_contour_filled(aes(fill = after_stat(level_mid)), bins = 12, alpha = 0.9) +
    geom_path(
      data = gel_line,
      aes(x = temp, y = press),
      inherit.aes = FALSE,
      color = "white",
      linewidth = phase_under_width
    ) +
    geom_path(
      data = invers_old_line,
      aes(x = temp, y = press),
      inherit.aes = FALSE,
      color = "white",
      linewidth = phase_under_width
    ) +
    geom_path(
      data = gel_line,
      aes(x = temp, y = press),
      inherit.aes = FALSE,
      color = chroma_phase[["lb"]],
      linewidth = phase_line_width
    ) +
    geom_path(
      data = invers_old_line,
      aes(x = temp, y = press),
      inherit.aes = FALSE,
      color = chroma_phase[["hii"]],
      linewidth = phase_line_width
    ) +
    geom_point(data = data_gptp, shape = 1, size = 0.2, alpha = 0.2, color = "black") +
    scale_fill_distiller(palette = "Greys", direction = 1) +
    theme_tiny() +
    theme(
      legend.position = c(0.35, 0.875),
      legend.direction = "horizontal"
    ) +
    labs(
      x = "Temperature (°C)",
      y = "Pressure (bar)",
      fill = "C-laurdan GP"
    )
}

if(write_surface_contours_gelfine_variants){
  plot_contour_gelfine_median = make_plot_contour_gelfine(gel_variant_median$line)
  ggsave(
    file.path(dir_smooth, str_glue("contours_gp_gelfine_median_{surface_method}_{stamp_hpfs}.pdf")),
    plot_contour_gelfine_median,
    width = 6,
    height = 4
  )

  plot_contour_gelfine_mean = make_plot_contour_gelfine(gel_variant_mean$line)
  ggsave(
    file.path(dir_smooth, str_glue("contours_gp_gelfine_mean_{surface_method}_{stamp_hpfs}.pdf")),
    plot_contour_gelfine_mean,
    width = 6,
    height = 4
  )

  plot_contour_gelfine_max = make_plot_contour_gelfine(gel_variant_max$line)
  ggsave(
    file.path(dir_smooth, str_glue("contours_gp_gelfine_max_{surface_method}_{stamp_hpfs}.pdf")),
    plot_contour_gelfine_max,
    width = 6,
    height = 4
  )
}

if(write_surface_contours_gelseries){
  plot_contour_gelseries = make_plot_contour_gelfine(gel_series_line)
  ggsave(
    file.path(dir_smooth, str_glue("contours_gp_gelseries_{series_method}_{surface_method}_{stamp_hpfs}.pdf")),
    plot_contour_gelseries,
    width = 6,
    height = 4
  )
}

if(write_surface_contours_phasecompare){
  topo_gptp %>%
    ggplot(
      aes(
        x = temp,
        y = press,
        z = gp
      )
    ) +
    facet_grid(cols = vars(cclass), rows = vars(bbone), scales = "free_x") +
    geom_contour_filled(aes(fill = after_stat(level_mid)), bins = 12, alpha = 0.85) +
    geom_path(data = gel_old_line, aes(x = temp, y = press), inherit.aes = FALSE, color = chroma_phase[["lb"]], linetype = "22", linewidth = 0.45, alpha = 0.8) +
    geom_path(data = gel_line, aes(x = temp, y = press), inherit.aes = FALSE, color = chroma_phase[["lb"]], linewidth = 0.7) +
    geom_point(data = data_gptp, shape = 1, size = 0.22, alpha = 0.22, color = "black") +
    scale_fill_distiller(palette = "Greys", direction = 1) +
    theme_tiny() +
    theme(
      legend.position = c(0.35, 0.875),
      legend.direction = "horizontal"
    ) +
    labs(
      x = "Temperature (°C)",
      y = "Pressure (bar)",
      fill = str_glue("C-laurdan GP surface\n{surface_method}")
    )
  ggsave(
    file.path(dir_smooth, str_glue("contours_gp_gelcompare_{surface_method}_{stamp_hpfs}.pdf")),
    width = 6,
    height = 4
  )
}

if(write_surface_contours_phasefinal){
  topo_gptp %>%
    ggplot(
      aes(
        x = temp,
        y = press,
        z = gp
      )
    ) +
    facet_grid(cols = vars(cclass), rows = vars(bbone), scales = "free_x") +
    geom_contour_filled(aes(fill = after_stat(level_mid)), bins = 12, alpha = 0.85) +
    geom_path(data = gel_line, aes(x = temp, y = press), inherit.aes = FALSE, color = chroma_phase[["lb"]], linewidth = 0.7) +
    geom_point(data = data_gptp, shape = 1, size = 0.22, alpha = 0.22, color = "black") +
    scale_fill_distiller(palette = "Greys", direction = 1) +
    theme_tiny() +
    theme(
      legend.position = c(0.35, 0.875),
      legend.direction = "horizontal"
    ) +
    labs(
      x = "Temperature (°C)",
      y = "Pressure (bar)",
      fill = str_glue("C-laurdan GP surface\n{surface_method}")
    )
  ggsave(
    file.path(dir_smooth, str_glue("contours_gp_gelgrad_{surface_method}_{stamp_hpfs}.pdf")),
    width = 6,
    height = 4
  )
}
