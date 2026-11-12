# Regenerate the Fig. 4G qRT-PCR GAPDH and derived columns of PMC11601897 in base R.
#
# Paper: Liu Z., Ke S.-R., Shi Z.-X., et al., "Dynamic transition of Tregs to cytotoxic phenotype
# amid systemic inflammation in Graves' ophthalmopathy", JCI Insight 2024; 9(22): e181488.
# https://doi.org/10.1172/jci.insight.181488
#
# Run:  Rscript replay.R     (base R only; exits non-zero if any cell fails to reproduce)

d <- read.csv("fig4g_qpcr.csv", encoding = "UTF-8", check.names = FALSE, colClasses = "character")

sheets <- c("Fig. 4G_TGFB1", "Fig. 4G_CTLA4", "Fig. 4G_KLRC1", "Fig. 4G_FGFBP2")
ref_group <- c("Fig. 4G_TGFB1" = 36L, "Fig. 4G_CTLA4" = 36L,
               "Fig. 4G_KLRC1" = 1L,  "Fig. 4G_FGFBP2" = 1L)

# --- 1. The generating recipe in R ------------------------------------------------------------
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
set.seed(123)
u_early <- runif(324, 26.7, 29.0)                # 324 earlier draws; note min(round(u_early, 3)) == 26.701
gapdh   <- round(runif(324, 26.701, 29.001), 3)  # stream positions 324..647 (1-indexed 325..648)

# --- 2. Compare GAPDH and recompute all 5 derived columns per sheet ---------------------------
total_ok <- 0L
total_n  <- 0L
gapdh_ok <- 0L

for (s in sheets) {
  sub <- d[d$Sheet == s, ]
  ct  <- as.numeric(sub$CT)
  pub_g <- as.numeric(sub$GAPDH)

  ok_g <- sum(abs(pub_g - gapdh) == 0)
  gapdh_ok <- gapdh_ok + ok_g

  # Recompute derived columns from CT and rounded 3-decimal GAPDH
  dct      <- ct - gapdh
  dct_mean <- colMeans(matrix(dct, nrow = 3))
  rg       <- ref_group[[s]]
  ref_rows <- ((rg - 1L) * 9L + 1L):(rg * 9L)
  ref_trip <- ((rg - 1L) * 3L + 1L):(rg * 3L)
  ddct     <- dct_mean - mean(dct[ref_rows])
  two_ddct <- 2^(-ddct)
  norm_two <- two_ddct / mean(two_ddct[ref_trip])

  idx3 <- seq(1L, 324L, by = 3L)
  ok_dct  <- sum(abs(as.numeric(sub[["△Ct"]]) - dct) < 1e-12)
  ok_mean <- sum(abs(as.numeric(sub[["△Ctmean"]][idx3]) - dct_mean) < 1e-12)
  ok_ddct <- sum(abs(as.numeric(sub[["△△Ct"]][idx3]) - ddct) < 1e-12)
  ok_two  <- sum(abs(as.numeric(sub[["2^-△△Ct"]][idx3]) - two_ddct) < 1e-12)
  ok_norm <- sum(abs(as.numeric(sub[["normolize(2^-△△Ct)"]][idx3]) - norm_two) < 1e-12)

  s_ok <- ok_g + ok_dct + ok_mean + ok_ddct + ok_two + ok_norm
  s_n  <- 324L + 324L + 4L * 108L
  cat(sprintf("%-16s: %4d of %4d cells reproduced (324 GAPDH + 756 derived)\n", s, s_ok, s_n))
  total_ok <- total_ok + s_ok
  total_n  <- total_n + s_n
}

cat(sprintf("\n%d of %d published cells reproduced (%d of 1296 GAPDH cells at 3 decimals, %d of 3024 derived cells).\n",
            total_ok, total_n, gapdh_ok, total_ok - gapdh_ok))
quit(status = if (total_ok == total_n) 0 else 1)
