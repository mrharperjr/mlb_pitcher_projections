# =============================================================================
# utils.R — constants, column helpers, count derivations, wOBA / wRC+ math
# =============================================================================
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(tibble)
  library(readr)
})

# ---- Constants ---------------------------------------------------------------

# Proportion stats (shrunk on the probability scale, modeled on the logit scale)
PROP_STATS <- c(
  # PA-outcome rates (same conditional definitions as the model targets)
  "hbp", "k", "bb", "hr", "hit", "xbh", "tr",
  # Swing decisions / contact (pitch-level, FanGraphs plate discipline)
  "o_swing", "z_swing", "o_contact", "z_contact", "zone",
  # Damage / batted-ball profile
  "barrel", "hardhit", "gb", "fb", "ld", "iffb", "pull"
)
# Continuous stats (shrunk on the raw scale)
CONT_STATS <- c("ev", "sprint")
ALL_STATS  <- c(PROP_STATS, CONT_STATS)

# Weights for seasons t-1, t-2, t-3 when building lagged features
# (Env LAG_WEIGHTS="1,0.9,0.8,0.7" tests a longer history; any length works.)
LAG_WEIGHTS_DEFAULT <- c(1.0, 0.8, 0.6)
LAG_WEIGHTS <- {
  lw <- suppressWarnings(as.numeric(strsplit(Sys.getenv("LAG_WEIGHTS", ""), ",")[[1]]))
  if (length(lw) >= 1 && all(is.finite(lw)) && all(lw > 0)) lw else LAG_WEIGHTS_DEFAULT
}

# brms response names (brms strips underscores, so keep them simple)
RESPS <- c(hbp = "yhbp", k = "yk", bb = "ybb", hr = "yhr",
           hit = "yhit", xbh = "yxbh", tr = "ytr")
TARGET_COLS <- c("yhbp", "n_hbp", "yk", "n_k", "ybb", "n_bb", "yhr", "n_hr",
                 "yhit", "n_hit")   #, "yxbh", "n_xbh", "ytr", "n_tr")

# ---- Column helpers ----------------------------------------------------------

# Find the first matching column name (case-insensitive). baseballr / FanGraphs
# column names have changed over time, so every column is looked up through this.
pick_col <- function(df, candidates, required = TRUE) {
  nm <- names(df)
  for (cand in candidates) {
    hit <- nm[tolower(nm) == tolower(cand)]
    if (length(hit)) return(hit[1])
  }
  if (required) {
    stop("None of these columns were found: ", paste(candidates, collapse = ", "),
         "\nAvailable columns:\n", paste(names(df), collapse = ", "), call. = FALSE)
  }
  NULL
}

get_col <- function(df, candidates, required = TRUE) {
  col <- pick_col(df, candidates, required)
  if (is.null(col)) return(rep(NA_real_, nrow(df)))
  df[[col]]
}

to_num <- function(x) suppressWarnings(as.numeric(gsub("[% ]", "", as.character(x))))

# FanGraphs returns percentages either as fractions (0.31) or percents (31.0)
as_frac <- function(x) {
  x <- to_num(x)
  if (any(x > 1.5, na.rm = TRUE)) x / 100 else x
}

# ---- Standardize a FanGraphs leaderboard pull ---------------------------------

standardize_fg <- function(raw) {
  g    <- function(...) get_col(raw, c(...))
  gopt <- function(...) get_col(raw, c(...), required = FALSE)

  tibble(
    season   = as.integer(to_num(g("Season", "season"))),
    fg_id    = as.character(g("playerid", "playerId", "IDfg")),
    mlbam_id = as.character(gopt("xMLBAMID", "mlbamid", "MLBAMID")),
    name     = as.character(g("PlayerName", "Name")),
    age      = to_num(g("Age")),
    throws   = as.character(g("Throws")),
    G   = to_num(g("G")),  GS = to_num(g("GS")),
    IP  = to_num(g("IP")),  TBF  = to_num(g("TBF")),
    BB  = to_num(g("BB")),  IBB = to_num(gopt("IBB")),
    HBP = to_num(gopt("HBP")),  H = to_num(g("H")),
    WP  = to_num(g("WP")),  SO  = to_num(g("SO")),
    HR  = to_num(g("HR")),
    # Plate discipline (pitch level)
    pitches   = to_num(gopt("Pitches")),
    balls     = to_num(gopt("Balls")),
    strikes   = to_num(gopt("Strikes")),
    o_swing   = as_frac(gopt("O-Swing_pct", "O-Swing%", "O_Swing_pct")),
    z_swing   = as_frac(gopt("Z-Swing_pct", "Z-Swing%", "Z_Swing_pct")),
    o_contact = as_frac(gopt("O-Contact_pct", "O-Contact%", "O_Contact_pct")),
    z_contact = as_frac(gopt("Z-Contact_pct", "Z-Contact%", "Z_Contact_pct")),
    zone      = as_frac(gopt("Zone_pct", "Zone%")),
    # Batted-ball profile
    gb_pct    = as_frac(gopt("GB_pct", "GB%")),
    fb_pct    = as_frac(gopt("FB_pct", "FB%")),
    ld_pct    = as_frac(gopt("LD_pct", "LD%")),
    iffb_pct  = as_frac(gopt("IFFB_pct", "IFFB%")),
    pull_pct  = as_frac(gopt("Pull_pct", "Pull%")),
    # Statcast quality of contact
    bbe         = to_num(gopt("Events")),
    barrel_pct  = as_frac(gopt("Barrel_pct", "Barrel%")),
    hardhit_pct = as_frac(gopt("HardHit_pct", "HardHit%")),
    ev          = to_num(gopt("EV")),
    # Pitch characteristics
    fb1_pct = as_frac(gopt("FB_pct1")),
    fb_velo = to_num(gopt("FBv")),
    sl_pct  = as_frac(gopt("SL_pct")),
    sl_velo = to_num(gopt("SL_pct")),
    cb_pct  = as_frac(gopt("CB_pct")),
    cb_velo = to_num(gopt("CBv")),
    ch_pct  = as_frac(gopt("CH_pct")),
    ch_velo = to_num(gopt("CHv"))
  )
}

# ---- Derive model counts ------------------------------------------------------
# The PA outcome is modeled as a chain of conditional binomials. Denominator is
# the wOBA denominator n = PA - IBB - SH (= AB + uBB + HBP + SF, ignoring CI).
#
#   HBP | n
#   K   | n - HBP
#   uBB | n - HBP - K
#   HR  | contact = n - HBP - K - uBB
#   H (non-HR) | in-play = contact - HR        ("BABIP-like")
#   XBH | non-HR hits
#   3B  | XBH
derive_counts <- function(d) {
  d %>%
    mutate(across(c(IBB, HBP, fb1_pct, sl_pct, cb_pct, ch_pct), ~ coalesce(.x, 0))) %>%
    mutate(
      n      = TBF - IBB,
      ubb    = BB - IBB,
      bip_ct = n - BB - HBP - SO,                    # balls in play incl. HR
      yhbp = HBP,              n_hbp = n,
      yk   = SO,               n_k   = n,
      ybb  = ubb,              n_bb  = n_k - SO,
      yhr  = HR,               n_hr  = n_bb - ubb,
      yhit = H - HR,           n_hit = n_hr - HR
      # yxbh = X2B + X3B,        n_xbh = yhit,
      # ytr  = X3B,              n_tr  = yxbh
    ) %>%
    filter(!is.na(n), n > 0, n_hit >= yhit, n_hit >= 0, ubb >= 0) %>%
    mutate(across(all_of(TARGET_COLS), as.integer))
}

# ---- Numerator / denominator columns for every feature stat ------------------
# Pitch-level denominators are approximated from Pitches, Zone%, Swing%.
add_stat_columns <- function(d) {
  d <- d %>%
    mutate(
      # If FanGraphs gave no Pitches column, approximate it (~3.9 pitches per PA)
      # so pitch-level features are not silently dropped.
      pitches = if_else(is.na(pitches), PA * 3.9, pitches),
      pz_out  = pitches * (1 - zone),
      pz_in   = pitches * zone,
      bbe_den = coalesce(bbe, bip_ct),

      hbp_num = yhbp, hbp_den = n_hbp,
      k_num   = yk,   k_den   = n_k,
      bb_num  = ybb,  bb_den  = n_bb,
      hr_num  = yhr,  hr_den  = n_hr,
      hit_num = yhit, hit_den = n_hit,
      xbh_num = yxbh, xbh_den = n_xbh,
      tr_num  = ytr,  tr_den  = n_tr,

      o_swing_num   = o_swing * pz_out,              o_swing_den   = pz_out,
      z_swing_num   = z_swing * pz_in,               z_swing_den   = pz_in,
      o_contact_num = o_contact * o_swing * pz_out,  o_contact_den = o_swing * pz_out,
      z_contact_num = z_contact * z_swing * pz_in,   z_contact_den = z_swing * pz_in,
      zone_num      = zone * pitches,                zone_den      = pitches,

      barrel_num  = barrel_pct * bbe_den,  barrel_den  = bbe_den,
      hardhit_num = hardhit_pct * bbe_den, hardhit_den = bbe_den,
      gb_num   = gb_pct * bip_ct,   gb_den   = bip_ct,
      fb_num   = fb_pct * bip_ct,   fb_den   = bip_ct,
      ld_num   = ld_pct * bip_ct,   ld_den   = bip_ct,
      pull_num = pull_pct * bip_ct, pull_den = bip_ct,
      iffb_num = iffb_pct * fb_pct * bip_ct, iffb_den = fb_pct * bip_ct,

      ev_num     = ev * bbe_den, ev_den = bbe_den,
      sprint_num = sprint,       sprint_den = 1
    )
  # Any missing piece -> contributes nothing (feature falls back to the prior)
  for (s in ALL_STATS) {
    num <- d[[paste0(s, "_num")]]
    den <- d[[paste0(s, "_den")]]
    bad <- is.na(num) | is.na(den) | !is.finite(num) | !is.finite(den) | den <= 0
    d[[paste0(s, "_num")]] <- ifelse(bad, 0, num)
    d[[paste0(s, "_den")]] <- ifelse(bad, 0, den)
  }
  d
}

# ---- wOBA / wRC+ --------------------------------------------------------------

# g: one-season constants list (lg_woba, woba_scale, wbb, whbp, w1b, w2b, w3b,
#    whr, lg_r_pa, lg_wrc_pa). r: list of per-n event rates (matrices or vectors).
woba_from_rates <- function(r, g) {
  g$wbb * r$BB + g$whbp * r$HBP + g$w1b * r$S1 + g$w2b * r$D2 +
    g$w3b * r$T3 + g$whr * r$HR
}

# FanGraphs: wRC+ = 100 * [wRAA/PA + lgR/PA + (lgR/PA - PF * lgR/PA)] / (lg wRC/PA)
# pf is the park factor as a ratio (1.00 = neutral), one value per player.
wrc_plus_from_woba <- function(woba, pf, g) {
  base <- (woba - g$lg_woba) / g$woba_scale
  park <- g$lg_r_pa * (2 - pf)
  base <- if (is.matrix(base)) sweep(base, 2, park, "+") else base + park
  100 * base / g$lg_wrc_pa
}

# Invert the formula: the park factor that reconciles a player's wOBA and wRC+.
# Absorbs team changes and any small mismatch between our constants and FG's.
implied_pf <- function(woba, wrc_plus, lg_woba, woba_scale, lg_r_pa, lg_wrc_pa) {
  ((woba - lg_woba) / woba_scale + 2 * lg_r_pa - wrc_plus / 100 * lg_wrc_pa) / lg_r_pa
}

get_consts <- function(consts, yr) {
  row <- consts %>% filter(season == yr)
  if (nrow(row) != 1) stop("No league constants for season ", yr, call. = FALSE)
  as.list(row)
}

# Sample-based CRPS (lower is better)
crps_sample <- function(x, y) {
  x <- sort(x); m <- length(x)
  mean(abs(x - y)) - sum((2 * seq_len(m) - m - 1) * x) / m^2
}
