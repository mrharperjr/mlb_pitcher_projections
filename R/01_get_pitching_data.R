# ==================================================================================
# 01_get_pitching_data.R — pull FanGraphs leaderboards, FG Guts
# ==================================================================================

FG_PAGE <- 200L  # FanGraphs can silently cap one response at 200 rows, so always page

get_fg_season <- function(yr) {
  pull <- function(pos, page) {
    baseballr::fg_pitcher_leaders(
      startseason = as.character(yr), endseason = as.character(yr),
      qual = "0", pos = pos, pageitems = as.character(FG_PAGE), pagenum = as.character(page)
    )
  }
  pull_all <- function(pos) {
    pages <- list(); seen <- character(); id_col <- NULL
    for (page in 1:30) {
      x <- pull(pos, page)
      if (is.null(x) || nrow(x) == 0) break
      if (is.null(id_col)) id_col <- intersect(c("playerid", "PlayerId", "xMLBAMID"), names(x))[1]
      ids <- if (is.na(id_col)) do.call(paste, c(x[1:min(4, ncol(x))], sep = "|")) else as.character(x[[id_col]])
      new <- !(ids %in% seen)
      if (!any(new)) break                      # page repeats earlier rows: no more data
      pages[[page]] <- x[new, , drop = FALSE]
      seen <- c(seen, ids[new])
      if (nrow(x) < FG_PAGE) break
      Sys.sleep(0.5)
    }
    out <- dplyr::bind_rows(pages)
    message(sprintf("  FanGraphs %d: %d pitchers over %d page(s)", yr, nrow(out), length(pages)))
    out
  }
  raw <- tryCatch(pull_all("np"), error = function(e) {
    message("  pos = 'np' failed for ", yr, " (", conditionMessage(e),
            "); retrying with pos = 'all' (pitchers included)")
    pull_all("all")
  })
  out <- standardize_fg(raw)
  out$season <- as.integer(yr)
  out
}

# get_guts <- function() {
#   raw <- baseballr::fg_guts()
#   g <- function(...) to_num(get_col(raw, c(...)))
#   tibble(
#     season     = as.integer(g("season", "Season")),
#     lg_woba    = g("lg_woba", "wOBA"),
#     woba_scale = g("woba_scale", "wOBAScale"),
#     wbb  = g("wbb", "wBB"),  whbp = g("whbp", "wHBP"),
#     w1b  = g("w1b", "w1B"),  w2b  = g("w2b", "w2B"),
#     w3b  = g("w3b", "w3B"),  whr  = g("whr", "wHR"),
#     lg_r_pa = g("lg_r_pa", "R/PA", "r_pa")
#   )
# }

# Returns list(d = player-season table, consts = league constants by season)
load_all_data <- function(seasons = 2015:2026, cache_dir = "data", refresh = FALSE) {
  dir.create(cache_dir, showWarnings = FALSE, recursive = TRUE)
  cached <- function(path, f) {
    if (!refresh && file.exists(path)) return(readRDS(path))
    x <- f()
    # Never cache an empty result (a failed pull), or later runs would reuse it
    if (!(is.data.frame(x) && nrow(x) == 0)) saveRDS(x, path)
    x
  }

  message("Pulling FanGraphs leaderboards...")
  fg <- map_dfr(seasons, function(yr) {
    path <- file.path(cache_dir, sprintf("fg_%d.rds", yr))
    # A cached season with exactly 200 rows is a truncated pull from before paging: redo it
    if (!refresh && file.exists(path) && nrow(readRDS(path)) == 200L) {
      message("  FanGraphs ", yr, ": cached file has exactly 200 rows (truncated); re-pulling")
      file.remove(path)
    }
    cached(path, function() { Sys.sleep(1); get_fg_season(yr) })
  })

  # message("Pulling FanGraphs Guts constants...")
  # guts <- cached(file.path(cache_dir, "guts.rds"), get_guts)

  # League wRC/PA (non-pitchers) — the wRC+ denominator. FG computes it by
  # league (AL/NL); we use MLB-wide and let the implied park factor absorb it.
  league <- fg %>%
    filter(!is.na(wRC), PA > 0) %>%
    group_by(season) %>%
    summarise(lg_wrc_pa = sum(wRC) / sum(PA), .groups = "drop")
  # consts <- guts %>% inner_join(league, by = "season") %>% arrange(season)

  d <- fg %>%
    derive_counts() %>%
    add_stat_columns() %>%
    # left_join(consts, by = "season") %>%
    # mutate(
    #   pf = implied_pf(wOBA, wRC_plus, lg_woba, woba_scale, lg_r_pa, lg_wrc_pa),
    #   pf = if_else(PA >= 50 & is.finite(pf), pmin(pmax(pf, 0.85), 1.20), 1)
    # ) %>%
    select(-any_of(c("lg_woba", "woba_scale", "wbb", "whbp", "w1b", "w2b",
                     "w3b", "whr", "lg_r_pa", "lg_wrc_pa")))

  # Sanity check: implied park factors should sit near 1.00 with a small spread
  message("Implied park factor by season (PA >= 200):")
  print(d %>% filter(PA >= 200) %>% group_by(season) %>%
          summarise(mean_pf = mean(pf), sd_pf = sd(pf), n = n(), .groups = "drop"))

  # Sanity check: a feature with no data silently contributes nothing
  cov <- map_dbl(ALL_STATS, ~ mean(d[[paste0(.x, "_den")]][d$PA >= 100] > 0))
  names(cov) <- ALL_STATS
  message("Share of hitters (PA >= 100) with data, by feature:")
  print(round(cov, 2))
  low <- names(cov)[cov < 0.5]
  if (length(low)) {
    warning("Features mostly missing (they will contribute nothing): ",
            paste(low, collapse = ", "), call. = FALSE)
  }

  list(d = d, consts = consts)
}
