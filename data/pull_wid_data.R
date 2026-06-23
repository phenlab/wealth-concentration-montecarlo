# =====================================================================
# pull_wid_data.R
# Regenerates data/wid_top_wealth_shares_world.csv from the WID.world API.
# ---------------------------------------------------------------------
# Run from the REPOSITORY ROOT:
#     Rscript data/pull_wid_data.R
#
# Output: data/wid_top_wealth_shares_world.csv  (columns: percentile, year, value)
#   exactly the file that wealth_montecarlo_v2.R expects to read.
#
# IMPORTANT (verify-before-trust):
#   The exact WID series is pinned by the parameters in the PARAMS block
#   below. WID revises its data roughly every July, so a freshly pulled
#   series can differ slightly from the one used in the analysis. To catch
#   both (a) a wrong parameter and (b) an upstream revision, this script
#   VALIDATES the pulled numbers against the known anchor values from the
#   analysis and refuses to overwrite the CSV if they are wildly off.
#   If you see a warning about small differences, that is most likely a
#   legitimate WID update, and you should note the new reference date.
# =====================================================================

suppressPackageStartupMessages({
  if (!requireNamespace("wid", quietly = TRUE)) {
    message("Installing the WID R tool (one time)...")
    if (!requireNamespace("devtools", quietly = TRUE)) install.packages("devtools")
    devtools::install_github("WIDworld/wid-r-tool")
  }
  library(wid)
  library(dplyr)
})

# ---- PARAMS: the exact series. Edit here if your pull differed. -------
INDICATOR <- "shweal"   # s = share, hweal = (household/personal) net wealth
AGES      <- 992        # 992 = adults (age 20+), the WID wealth standard
POP       <- "j"        # j  = equal-split individuals, the WID wealth standard
AREA      <- "WO"       # WO = World. (The world distribution WID reports is
#     PPP-based; if your original used a different
#     world code, set it here. The validation below
#     will flag a mismatch either way.)
RUNGS     <- c("p99p100", "p99.9p100", "p99.99p100", "p99.999p100")
YEARS     <- 1990:2024  # context from 1990; the model estimates from 1995

# ---- 1. Download ------------------------------------------------------
message(sprintf("Downloading %s%d%s for area %s, %d rungs, %d-%d ...",
                INDICATOR, AGES, POP, AREA, length(RUNGS), min(YEARS), max(YEARS)))

raw <- download_wid(
  indicators = INDICATOR,
  areas      = AREA,
  years      = YEARS,
  perc       = RUNGS,
  ages       = AGES,
  pop        = POP
)

if (is.null(raw) || nrow(raw) == 0) {
  stop("download_wid() returned no rows. Check the PARAMS block (indicator, area, ages, pop, rungs).")
}

# ---- 2. Shape to the format the model expects ------------------------
# download_wid returns: country, variable, percentile, year, value
out <- raw %>%
  select(percentile, year, value) %>%
  filter(percentile %in% RUNGS) %>%
  arrange(percentile, year)

# ---- 3. Self-validation against the analysis anchors -----------------
# These are the values the published analysis was built on. A close match
# means you reproduced the right series; a large gap means wrong params or
# a major upstream revision worth investigating before you trust the file.
anchors <- tibble::tribble(
  ~percentile,      ~year, ~expected,
  "p99.99p100",     1995,  0.0683,
  "p99.99p100",     2024,  0.1092,
  "p99.999p100",    1995,  0.0339,
  "p99.999p100",    2024,  0.0627
)

check <- anchors %>%
  left_join(out, by = c("percentile", "year")) %>%
  mutate(abs_diff = abs(value - expected),
         rel_diff = abs_diff / expected)

cat("\n--- Validation against analysis anchors ---\n")
for (i in seq_len(nrow(check))) {
  r <- check[i, ]
  got <- if (is.na(r$value)) "MISSING" else sprintf("%.4f", r$value)
  cat(sprintf("  %-13s %d  expected %.4f  got %s\n",
              r$percentile, r$year, r$expected, got))
}

if (any(is.na(check$value))) {
  stop("\nOne or more anchor rows are MISSING from the pull. ",
       "The parameters almost certainly need adjusting (see PARAMS block).")
}

worst <- max(check$rel_diff)
if (worst > 0.10) {
  stop(sprintf(paste0("\nAnchors are off by up to %.1f%%, which is too large to be a routine ",
                      "WID revision. Do not trust this file; re-check the PARAMS block."), worst * 100))
} else if (worst > 0.02) {
  warning(sprintf(paste0("Anchors differ by up to %.1f%%. This is most likely a legitimate WID ",
                         "data revision since the analysis was run. The file was written, but note ",
                         "the change and consider re-running the model."), worst * 100))
} else {
  cat(sprintf("  OK: all anchors within %.1f%% of the analysis values.\n", worst * 100))
}

# ---- 4. Write the file the model reads -------------------------------
dir.create("data", showWarnings = FALSE)
write.csv(out, "data/wid_top_wealth_shares_world.csv", row.names = FALSE)
cat(sprintf("\nWrote data/wid_top_wealth_shares_world.csv  (%d rows, %d rungs, %d-%d)\n",
            nrow(out), length(unique(out$percentile)), min(out$year), max(out$year)))
cat("You can now run:  Rscript wealth_montecarlo_v2.R\n")