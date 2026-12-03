#!/usr/bin/env Rscript
# =============================================================================
# hPSMC with MSMC2: divergence time from a two-species pseudo-diploid
#
# After Cahill JA, Soares AER, Green RE, Shapiro B (2016) Phil Trans R Soc B
# 371:20150138 (https://github.com/jacahill/hPSMC), with MSMC2 in place of PSMC
# and msprime in place of ms.
#
#   hpsmc.R setup   --data hybrid.final.txt --mu MU --gen YEARS [--ne NE]
#                   [--tmin YEARS --tmax YEARS] [--n N] [--out PREFIX]
#   hpsmc.R compare --data hybrid.final.txt --mu MU --gen YEARS --ne NE
#                   --sims sims.tsv [--title TEXT] [--out PREFIX] SIM.final.txt ...
#
# setup:   estimates the ancestral (pre-divergence) Ne from the pseudo-diploid curve,
#          unless --ne is given, and a grid of divergence times to simulate, unless
#          --tmin/--tmax are given. Writes PREFIX.ne.txt and PREFIX.sims.tsv.
# compare: hPSMC step 5. A simulation is consistent with the data if its curve crosses
#          the data curve where Ne is between 1.5x and 10x the ancestral Ne. The
#          divergence time lies between the youngest too-old simulation and the oldest
#          too-young simulation. Writes PREFIX.estimate.txt, PREFIX.simulations.tsv,
#          PREFIX.pdf and PREFIX.png.
# =============================================================================

args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 0 || args[1] %in% c("-h", "--help")) {
  cat(readLines(sub("--file=", "", grep("--file=", commandArgs(), value = TRUE)))[2:23], sep = "\n")
  quit(status = 0)
}
mode <- args[1]
args <- args[-1]
opt <- list(out = "hpsmc", n = "12", files = character(0))
i <- 1
while (i <= length(args)) {
  if (startsWith(args[i], "--")) {
    opt[[gsub("-", "_", sub("^--", "", args[i]))]] <- args[i + 1]
    i <- i + 2
  } else {
    opt$files <- c(opt$files, args[i]); i <- i + 1
  }
}
need <- function(...) for (k in c(...)) if (is.null(opt[[k]])) stop("missing --", k, call. = FALSE)
need("data", "mu", "gen")
mu  <- as.numeric(opt$mu)
gen <- as.numeric(opt$gen)

LO <- 1.5   # hPSMC window: 1.5x to 10x the ancestral Ne
HI <- 10

# ---- MSMC2 output -> generations and Ne --------------------------------------------
read_msmc <- function(path) {
  d <- read.table(path, header = TRUE)
  data.frame(t0 = d$left_time_boundary / mu, t1 = d$right_time_boundary / mu,
             ne = (1 / d$lambda) / (2 * mu))
}

# Segments to trust: drop the oldest group of segments that share one value (MSMC2
# estimates it poorly, as in MSMC2 Pretty Plot) and the first, most recent segment.
core <- function(d) {
  n <- nrow(d)
  last <- n
  while (last > 2 && isTRUE(all.equal(d$ne[last - 1], d$ne[n]))) last <- last - 1
  d[2:max(2, last - 1), ]
}

# Ancestral Ne: harmonic mean of the segments within 1.5x of the lowest Ne
ancestral_ne <- function(d) {
  c <- core(d)
  keep <- c$ne <= 1.5 * min(c$ne)
  1 / mean(1 / c$ne[keep])
}

# Time (generations) at which the curve, read from the present back in time, first
# drops below h: the recent edge of the first segment with Ne < h. Reading from the
# present avoids the upward drift MSMC2 often shows in the oldest segments.
crossing <- function(d, h) {
  c <- core(d)
  j <- which(c$ne < h)
  if (!length(j) || j[1] == 1) return(NA_real_)
  c$t0[j[1]]
}

signif_years <- function(y) signif(y, 2)

data <- read_msmc(opt$data)

if (mode == "setup") {
  ne <- if (!is.null(opt$ne) && nzchar(opt$ne)) as.numeric(opt$ne) else ancestral_ne(data)
  given <- function(k) !is.null(opt[[k]]) && nzchar(opt[[k]])
  t_lo <- crossing(data, LO * ne)
  t_hi <- crossing(data, HI * ne)
  if (is.na(t_lo) && !(given("tmin") && given("tmax"))) {
    # A valid result (e.g. two samples of one population): report it and stop here,
    # without simulations. The pipeline goes on with the other pairs.
    msg <- sprintf(paste0(
      "No clear divergence signal: the pseudo-diploid curve never rises above %.1fx the ancestral Ne (%.0f).\n",
      "Expected for two samples of the same population, or a split too recent to detect.\n",
      "To simulate anyway, set --hpsmc_ne, --hpsmc_tmin and --hpsmc_tmax."), LO, ne)
    writeLines(msg, paste0(opt$out, ".no_signal.txt"))
    cat(msg, "\n")
    quit(status = 0)
  }
  if (is.na(t_hi)) t_hi <- core(data)$t0[1]
  tmin <- if (given("tmin")) as.numeric(opt$tmin) / gen else 0.2 * t_hi
  tmax <- if (given("tmax")) as.numeric(opt$tmax) / gen else 2 * t_lo
  if (!(tmax > tmin)) stop("--tmax must be larger than --tmin", call. = FALSE)
  n <- as.integer(opt$n)
  years <- unique(signif_years(exp(seq(log(tmin * gen), log(tmax * gen), length.out = n))))
  sims <- data.frame(sim = sprintf("T%s", format(years, scientific = FALSE, trim = TRUE)),
                     years = years, generations = years / gen, ne = round(ne))
  write.table(sims, paste0(opt$out, ".sims.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  writeLines(sprintf("%.0f", ne), paste0(opt$out, ".ne.txt"))
  cat(sprintf("Ancestral Ne %s: %.0f\n", if (is.null(opt$ne) || !nzchar(opt$ne)) "(estimated)" else "(given)", ne))
  cat(sprintf("Data curve falls below %gx Ne at %.0f years and below %gx Ne at %.0f years ago\n", HI, t_hi * gen, LO, t_lo * gen))
  cat(sprintf("Simulating %d divergence times: %s years\n", nrow(sims), paste(years, collapse = ", ")))
  quit(status = 0)
}

if (mode != "compare") stop("mode must be setup or compare", call. = FALSE)
need("ne", "sims")
for (pkg in c("ggplot2", "scales")) if (!requireNamespace(pkg, quietly = TRUE)) stop("R package ", pkg, " missing")
suppressPackageStartupMessages(library(ggplot2))

ne   <- as.numeric(opt$ne)
sims <- read.delim(opt$sims)
hs   <- ne * exp(seq(log(LO), log(HI), length.out = 25))
t_data <- sapply(hs, function(h) crossing(data, h))

res <- do.call(rbind, lapply(seq_len(nrow(sims)), function(k) {
  b <- basename(opt$files)
  f <- opt$files[b == paste0(sims$sim[k], ".final.txt") | endsWith(b, paste0("_", sims$sim[k], ".final.txt"))]
  if (length(f) != 1) stop("no MSMC2 result for simulation ", sims$sim[k], call. = FALSE)
  d <- read_msmc(f)
  t_sim <- sapply(hs, function(h) crossing(d, h))
  r <- log(t_sim / t_data)
  r <- r[is.finite(r)]
  cls <- if (!length(r)) "no overlap" else if (all(r > 0)) "too old" else if (all(r < 0)) "too young" else "consistent"
  data.frame(sim = sims$sim[k], years = sims$years[k], generations = sims$generations[k],
             class = cls, mean_log_ratio = if (length(r)) mean(r) else NA,
             sim_ancestral_ne = round(ancestral_ne(d)), file = f)
}))
res <- res[order(res$years), ]

young <- res$years[res$class == "too young"]
old   <- res$years[res$class == "too old"]
cons  <- res$years[res$class == "consistent"]
lower <- if (length(young)) max(young) else NA
upper <- if (length(old)) min(old) else NA

# Point estimate: where the mean log ratio of crossing times reaches 0 (log-linear interpolation)
ok <- is.finite(res$mean_log_ratio)
best <- NA
if (sum(ok) >= 2) {
  x <- log(res$years[ok]); y <- res$mean_log_ratio[ok]
  j <- which(diff(sign(y)) != 0)
  if (length(j)) {
    j <- j[1]
    best <- exp(x[j] - y[j] * (x[j + 1] - x[j]) / (y[j + 1] - y[j]))
  }
}

sim_ne <- median(res$sim_ancestral_ne)
ne_ok  <- abs(log(sim_ne / ne)) < log(1.25)
fmt <- function(y) if (is.na(y)) "NA" else format(round(y), big.mark = ",", scientific = FALSE)
msg <- c(
  "hPSMC (MSMC2) divergence time estimate",
  sprintf("mu = %g per site per generation, generation time = %g years", mu, gen),
  sprintf("Ancestral Ne used in the simulations: %s", fmt(ne)),
  sprintf("Ancestral Ne re-estimated from the simulations (median): %s%s", fmt(sim_ne),
          if (ne_ok) " (agrees within 25%)" else
            " -- DIFFERS by more than 25%: re-run with --hpsmc_ne set to a better value (hPSMC step 5A)"),
  "",
  sprintf("Consistent simulations (cross the data between %gx and %gx Ne): %s", LO, HI,
          if (length(cons)) paste(paste(sapply(cons, fmt), collapse = ", "), "years") else "none"),
  sprintf("Divergence time: between %s and %s years ago", fmt(lower), fmt(upper)),
  sprintf("  (%s to %s generations)", fmt(lower / gen), fmt(upper / gen)),
  sprintf("Point estimate (interpolated): %s years ago", fmt(best)),
  ""
)
if (is.na(lower)) msg <- c(msg, "No simulation is too young: lower the youngest time (--hpsmc_tmin) and re-run with -resume.")
if (is.na(upper)) msg <- c(msg, "No simulation is too old: raise the oldest time (--hpsmc_tmax) and re-run with -resume.")
if (!is.na(lower) && !is.na(upper))
  msg <- c(msg, sprintf("To narrow the range, re-run with -resume --hpsmc_tmin %s --hpsmc_tmax %s", round(lower), round(upper)))
writeLines(msg, paste0(opt$out, ".estimate.txt"))
cat(msg, sep = "\n")
write.table(res[, names(res) != "file"], paste0(opt$out, ".simulations.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# ---- Plot -------------------------------------------------------------------------------
steps <- function(d, label, years) {
  c <- core(d)
  data.frame(x = c(c$t0, c$t1[nrow(c)]) * gen, y = c(c$ne, c$ne[nrow(c)]), curve = label, years = years)
}
sim_curves <- do.call(rbind, lapply(seq_len(nrow(res)), function(k)
  steps(read_msmc(res$file[k]), res$sim[k], res$years[k])))
sim_curves$class <- res$class[match(sim_curves$curve, res$sim)]
dat <- steps(data, "data", NA)
dat <- dat[dat$x > 0, ]
sim_curves <- sim_curves[sim_curves$x > 0, ]

xr <- range(c(dat$x, sim_curves$x))
p <- ggplot() +
  annotate("rect", xmin = xr[1] / 2, xmax = xr[2] * 2, ymin = LO * ne, ymax = HI * ne, alpha = 0.15, fill = "steelblue") +
  geom_hline(yintercept = ne, linetype = "dashed", colour = "grey40") +
  geom_step(data = sim_curves, aes(x, y, group = curve, colour = years,
                                   linetype = class == "consistent"), linewidth = 0.6, direction = "hv") +
  geom_step(data = dat, aes(x, y), colour = "black", linewidth = 1.3, direction = "hv") +
  scale_x_log10(labels = scales::label_comma(), name = sprintf("Years ago (mu = %g, g = %g)", mu, gen)) +
  scale_y_log10(labels = scales::label_comma(), name = "Effective population size (Ne)") +
  coord_cartesian(ylim = c(ne / 3, HI * ne * 5)) +
  scale_colour_viridis_c(name = "Simulated\ndivergence\n(years)", trans = "log10", labels = scales::label_comma()) +
  scale_linetype_manual(values = c(`TRUE` = "solid", `FALSE` = "22"), guide = "none") +
  labs(title = if (!is.null(opt$title)) opt$title else "hPSMC (MSMC2)",
       subtitle = sprintf("Divergence %s - %s years ago; shaded: %g-%gx ancestral Ne (%s); solid: consistent simulations",
                          fmt(lower), fmt(upper), LO, HI, fmt(ne))) +
  theme_bw(base_size = 11) + theme(plot.subtitle = element_text(size = 8.5))
if (!is.na(lower)) p <- p + geom_vline(xintercept = lower, colour = "firebrick", linetype = "dotted")
if (!is.na(upper)) p <- p + geom_vline(xintercept = upper, colour = "firebrick", linetype = "dotted")
for (ext in c("pdf", "png")) ggsave(paste0(opt$out, ".", ext), p, width = 8.5, height = 5, dpi = 200)
