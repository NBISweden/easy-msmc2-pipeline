#!/usr/bin/env Rscript
# =============================================================================
# MSMC2 Pretty Plot
#
# Plot one or more MSMC2 results (*.final.txt) without editing any code.
#
#   Rscript plot_msmc2.R --mu 1.5e-8 --gen 1 popA.final.txt popB.final.txt
#   Rscript plot_msmc2.R --mu 1.5e-8 --gen 1 results/msmc2_output/
#   Rscript plot_msmc2.R --mu-per-year 2.61e-9 --gen 8 palm.final.txt
#
# Run with --help for all options.
# =============================================================================

usage <- "
Usage: Rscript plot_msmc2.R (--mu RATE | --mu-per-year RATE) --gen YEARS [options] INPUT [INPUT ...]

INPUT is an MSMC2 *.final.txt file or a folder. For a folder, every
*.final.txt in it is plotted, and its per_individual/ subfolder (if any)
is used for --individuals.

Required:
  --mu RATE          mutation rate per site PER GENERATION (e.g. 1.25e-8 for humans)
    or
  --mu-per-year RATE mutation rate per site PER YEAR (e.g. 2.61e-9 for palms); it is
                     multiplied by --gen to get the rate per generation
  --gen YEARS        generation time in years (e.g. 30)

  Times: years = MSMC2 time / mu * gen. Ne = (1 / lambda) / (2 * mu), with mu per
  generation. A per-year rate given to --mu would make both times and Ne too large
  by a factor of --gen.

Options:
  -o, --output FILE  output file; .pdf, .png or .svg (default: MSMC2_plot.pdf).
                     Several files: -o plot.pdf,plot.png
                     No extension (-o plot): saves plot.pdf and plot.png
  --title TEXT       plot title
  --subtitle TEXT    plot subtitle (default: none)
  --labels A,B,...   legend labels, in the same order as the inputs
                     (default: file names without .final.txt)
  --individuals      also draw per-individual results as thin faded lines in the
                     colour of their population. Files must be named
                     <population>_*.final.txt and are taken from per_individual/
                     inside each input folder (easy-msmc2 layout), or from:
  --individuals-dir DIR
                     folder with the per-individual results (implies --individuals)
  --trim-oldest N    hide the N oldest time segments (default: auto = the last
                     group of segments that share the same value, which MSMC2
                     estimates poorly; 0 shows everything)
  --trim-recent N    hide the N most recent time segments (default: 0;
                     auto = the first group sharing the same value)
  --ymax N           upper limit of the y axis (zooms; no data is dropped).
                     Default: auto = fitted to the curves, ignoring single steps
                     more than 10 times a curve's median Ne (they run off the top).
                     --ymax full fits the axis to every step.
  --xmin N, --xmax N limits of the x axis, in years
  --log-y            logarithmic y axis
  --width N          plot width in inches (default: 8)
  --height N         plot height in inches (default: 5)
  --table FILE       also write the scaled values (years, Ne) to a TSV file
  -h, --help         show this help
"

# ---- Packages -----------------------------------------------------------------
for (pkg in c("ggplot2", "scales")) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop(sprintf("R package '%s' is not installed. Install it with:\n  install.packages(\"%s\")",
                 pkg, pkg), call. = FALSE)
  }
}
suppressPackageStartupMessages(library(ggplot2))

# ---- Command line -----------------------------------------------------------------
parse_args <- function(args) {
  opt <- list(output = "MSMC2_plot.pdf", width = 8, height = 5,
              trim_oldest = "auto", trim_recent = "0", inputs = character(0),
              individuals = FALSE, log_y = FALSE)
  value_opts <- c("--mu", "--mu-per-year", "--gen", "-o", "--output", "--title", "--subtitle", "--labels", "--ymax",
                  "--xmin", "--xmax", "--trim-oldest", "--trim-recent", "--width", "--height", "--table", "--individuals-dir")
  i <- 1
  while (i <= length(args)) {
    a <- args[i]
    if (a %in% c("-h", "--help")) { cat(usage); quit(status = 0) }
    if (a == "--log-y") { opt$log_y <- TRUE; i <- i + 1; next }
    if (a == "--individuals") { opt$individuals <- TRUE; i <- i + 1; next }
    if (a %in% value_opts) {
      if (i == length(args)) stop("missing value for ", a, call. = FALSE)
      key <- sub("^-+", "", a)
      key <- switch(key, o = "output", key)
      opt[[gsub("-", "_", key)]] <- args[i + 1]
      i <- i + 2; next
    }
    if (startsWith(a, "-")) stop("unknown option: ", a, "\n", usage, call. = FALSE)
    opt$inputs <- c(opt$inputs, a); i <- i + 1
  }
  opt
}

opt <- parse_args(commandArgs(trailingOnly = TRUE))
if (length(commandArgs(trailingOnly = TRUE)) == 0) { cat(usage); quit(status = 0) }
if (!is.null(opt$individuals_dir)) opt$individuals <- TRUE
if (is.null(opt$gen)) stop("--gen is required\n", usage, call. = FALSE)
if (is.null(opt[["mu"]]) == is.null(opt[["mu_per_year"]])) {
  stop("give the mutation rate once: --mu (per generation) or --mu-per-year (per year)\n", usage, call. = FALSE)
}
if (length(opt$inputs) == 0) stop("no input files given\n", usage, call. = FALSE)

num <- function(x, name) {
  v <- suppressWarnings(as.numeric(x))
  if (is.na(v)) stop(sprintf("%s must be a number (got '%s')", name, x), call. = FALSE)
  v
}
gen <- num(opt$gen, "--gen")
if (gen <= 0) stop("--gen must be greater than 0", call. = FALSE)
if (!is.null(opt[["mu_per_year"]])) {
  mu_year <- num(opt[["mu_per_year"]], "--mu-per-year")
  mu <- mu_year * gen
  message(sprintf("Mutation rate: %g per year x %g years per generation = %g per site per generation",
                  mu_year, gen, mu))
} else {
  mu <- num(opt[["mu"]], "--mu")
}
if (mu > 1e-6 || mu < 1e-11) {
  warning(sprintf("--mu %g looks unusual; it should be per site per generation", mu), call. = FALSE)
}

# ---- Inputs -----------------------------------------------------------------------
# Expand folders into their *.final.txt files
files <- character(0); folders <- character(0)
for (inp in opt$inputs) {
  if (dir.exists(inp)) {
    f <- sort(list.files(inp, pattern = "\\.final\\.txt$", full.names = TRUE))
    if (length(f) == 0) stop("no *.final.txt files in folder ", inp, call. = FALSE)
    files <- c(files, f); folders <- c(folders, inp)
  } else if (file.exists(inp)) {
    files <- c(files, inp)
  } else {
    stop("input not found: ", inp, call. = FALSE)
  }
}

# Default labels: file name without .final.txt (and without easy-msmc2's
# _nomask / _map_k<K> tag, unless that would make two labels identical)
make_labels <- function(paths) {
  full  <- sub("(\\.final)?\\.txt$", "", basename(paths))
  short <- sub("_(nomask|map_k[0-9]+)$", "", full)
  if (anyDuplicated(short)) full else short
}
if (!is.null(opt$labels)) {
  labels <- trimws(strsplit(opt$labels, ",")[[1]])
  if (length(labels) != length(files)) {
    stop(sprintf("--labels has %d names but there are %d inputs:\n  %s",
                 length(labels), length(files), paste(files, collapse = "\n  ")), call. = FALSE)
  }
} else {
  labels <- make_labels(files)
}

# Read one MSMC2 result and convert to years and Ne.
# Each row is a time segment [left, right) with a constant Ne.
#
# The oldest segments are poorly estimated (few coalescences that far back) and
# often show a huge, uninformative jump in Ne. MSMC2 ties them together (the
# default time pattern ends in 1*2+1*3), so by default the last run of segments
# with identical lambda is dropped (--trim-oldest auto). The most recent segment
# starts at 0, which cannot be shown on a log axis; it is drawn with the same
# width ratio as its neighbour.
trim_count <- function(lambda, setting, what) {
  if (setting == "auto") {
    r <- rle(lambda)
    return(r$lengths[length(r$lengths)])
  }
  k <- suppressWarnings(as.integer(setting))
  if (is.na(k) || k < 0) stop(what, " must be 'auto' or a number >= 0", call. = FALSE)
  k
}

read_msmc2 <- function(path, label) {
  d <- tryCatch(read.table(path, header = TRUE),
                error = function(e) stop("cannot read ", path, ": ", conditionMessage(e), call. = FALSE))
  need <- c("left_time_boundary", "right_time_boundary", "lambda")
  if (!all(need %in% names(d))) {
    stop(path, " does not look like an MSMC2 *.final.txt file (columns: ",
         paste(names(d), collapse = ", "), ")", call. = FALSE)
  }
  n_old <- trim_count(d$lambda, opt$trim_oldest, "--trim-oldest")
  n_new <- trim_count(rev(d$lambda), opt$trim_recent, "--trim-recent")
  keep <- seq_len(nrow(d))
  keep <- keep[keep > n_new & keep <= nrow(d) - n_old]
  if (length(keep) < 3) {
    stop(path, ": fewer than 3 time segments left after trimming", call. = FALSE)
  }
  if (n_old + n_new > 0) {
    message(sprintf("%s: hiding %d oldest and %d most recent segments", label, n_old, n_new))
  }
  d <- d[keep, ]
  n <- nrow(d)
  left  <- d$left_time_boundary
  right <- suppressWarnings(as.numeric(d$right_time_boundary))
  if (left[1] <= 0) left[1] <- right[1]^2 / right[2]
  end <- if (is.finite(right[n])) right[n] else left[n] * left[n] / left[n - 1]
  x  <- c(left, end)
  ne <- (1 / d$lambda) / (2 * mu)
  data.frame(years = x / mu * gen, Ne = c(ne, ne[n]), Population = label,
             stringsAsFactors = FALSE)
}

pop_data <- do.call(rbind, Map(read_msmc2, files, labels))
pop_data$Population <- factor(pop_data$Population, levels = unique(labels))

# Per-individual results
ind_data <- NULL
if (opt$individuals) {
  ind_dirs <- if (!is.null(opt$individuals_dir)) opt$individuals_dir else file.path(folders, "per_individual")
  ind_files <- unlist(lapply(ind_dirs[dir.exists(ind_dirs)], list.files,
                             pattern = "\\.final\\.txt$", full.names = TRUE))
  if (length(ind_files) == 0) {
    warning("--individuals: no per-individual *.final.txt files found", call. = FALSE)
  } else {
    # Match each file to a population label by prefix (<population>_...) and,
    # for easy-msmc2 output, by the same mask tag
    pops_full <- sub("(\\.final)?\\.txt$", "", basename(files))
    rows <- list()
    for (f in ind_files) {
      b <- sub("(\\.final)?\\.txt$", "", basename(f))
      tag <- regmatches(b, regexpr("_(nomask|map_k[0-9]+)$", b))
      hit <- which(vapply(seq_along(labels), function(k) {
        base <- sub("_(nomask|map_k[0-9]+)$", "", pops_full[k])
        ktag <- regmatches(pops_full[k], regexpr("_(nomask|map_k[0-9]+)$", pops_full[k]))
        startsWith(b, paste0(base, "_")) && identical(tag, ktag)
      }, logical(1)))
      if (length(hit) >= 1) {
        r <- read_msmc2(f, as.character(labels[hit[1]]))
        r$Individual <- b
        rows[[length(rows) + 1]] <- r
      }
    }
    if (length(rows) == 0) {
      warning("--individuals: no per-individual file name starts with a population name", call. = FALSE)
    } else {
      ind_data <- do.call(rbind, rows)
      ind_data$Population <- factor(ind_data$Population, levels = levels(pop_data$Population))
      message(sprintf("Individuals: %d files", length(rows)))
    }
  }
}

# ---- Axes ------------------------------------------------------------------------------
# Years ago as "500 ya", "20 kya", "1.5 Mya"
time_labels <- function(x) {
  fmt <- function(v) format(v, scientific = FALSE, trim = TRUE, drop0trailing = TRUE)
  vapply(x, function(y) {
    if (is.na(y)) return("")
    if (y >= 1e6) paste0(fmt(y / 1e6), " Mya")
    else if (y >= 1e3) paste0(fmt(y / 1e3), " kya")
    else paste0(fmt(y), " ya")
  }, character(1))
}
# 1-2-5 breaks and 1..9 minor breaks covering the data
log_breaks_125 <- function(lims) {
  e <- floor(log10(lims[1])):ceiling(log10(lims[2]))
  b <- sort(as.vector(outer(c(1, 2, 5), 10^e)))
  b[b >= lims[1] & b <= lims[2]]
}
log_minor <- function(lims) {
  e <- floor(log10(lims[1])):ceiling(log10(lims[2]))
  b <- sort(as.vector(outer(c(1.5, 3, 4, 6, 7, 8, 9), 10^e)))
  b[b >= lims[1] & b <= lims[2]]
}

all_years <- c(pop_data$years, if (!is.null(ind_data)) ind_data$years)
xlim <- range(all_years)
if (!is.null(opt$xmin)) xlim[1] <- num(opt$xmin, "--xmin")
if (!is.null(opt$xmax)) xlim[2] <- num(opt$xmax, "--xmax")
ylim <- NULL
ymax_opt <- if (is.null(opt$ymax)) "auto" else opt$ymax
if (ymax_opt == "auto" && !opt$log_y) {
  # Ignore extreme, isolated steps (e.g. a huge Ne in the most recent segments)
  # so they don't squash the other curves; they are drawn up to the top edge.
  cap <- function(ne) { m <- median(ne); max(ne[ne <= 10 * m]) }
  caps <- tapply(pop_data$Ne, pop_data$Population, cap)
  top <- max(caps) * 1.05
  over <- names(caps)[tapply(pop_data$Ne, pop_data$Population, max) > top]
  if (length(over) > 0) {
    ylim <- c(0, top)
    message(sprintf("y axis limited to %s; steps above it in: %s (use --ymax full to show them)",
                    format(round(top), big.mark = ",", scientific = FALSE),
                    paste(over, collapse = ", ")))
  }
} else if (!ymax_opt %in% c("auto", "full")) {
  ylim <- c(if (opt$log_y) min(pop_data$Ne) else 0, num(ymax_opt, "--ymax"))
}

# ---- Plot --------------------------------------------------------------------------------
n_pop <- nlevels(pop_data$Population)
colours <- if (n_pop <= 9) {
  scales::brewer_pal(palette = "Set1")(max(3, n_pop))[seq_len(n_pop)]
} else {
  scales::hue_pal()(n_pop)
}
names(colours) <- levels(pop_data$Population)

# linewidth replaced size for lines in ggplot2 3.4
lw <- if (utils::packageVersion("ggplot2") >= "3.4.0") "linewidth" else "size"
step_layer <- function(data, width, alpha, group) {
  args <- list(data = data, mapping = aes(x = years, y = Ne, colour = Population, group = .data[[group]]),
               alpha = alpha, direction = "hv")
  args[[lw]] <- width
  do.call(geom_step, args)
}

title <- if (!is.null(opt$title)) opt$title else
  if (n_pop == 1) paste(levels(pop_data$Population), "demographic history") else "Comparative demographic history"

p <- ggplot()
if (!is.null(ind_data)) p <- p + step_layer(ind_data, 0.4, 0.45, "Individual")
p <- p + step_layer(pop_data, 1, 1, "Population") +
  scale_colour_manual(values = colours) +
  scale_x_continuous(trans = "log10", breaks = log_breaks_125, minor_breaks = log_minor,
                     labels = time_labels) +
  coord_cartesian(xlim = xlim, ylim = ylim) +
  labs(title = title,
       subtitle = opt$subtitle,
       x = "Years ago (log scale)", y = "Effective population size (Ne)", colour = NULL) +
  theme_classic() +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"),
        plot.margin = margin(5.5, 20, 5.5, 5.5),
        plot.subtitle = element_text(hjust = 0.5, size = 9, colour = "gray40"),
        axis.title = element_text(size = 12),
        legend.position = if (n_pop > 1) "bottom" else "none",
        panel.grid.major = element_line(colour = "gray80", linetype = "dotted"),
        panel.grid.minor = element_line(colour = "gray90", linetype = "dotted"))
p <- p + if (opt$log_y) {
  scale_y_continuous(trans = "log10", labels = scales::comma)
} else {
  scale_y_continuous(labels = scales::comma, expand = expansion(mult = c(0, 0.05)),
                     limits = if (is.null(ylim)) c(0, NA) else NULL)
}

outs <- trimws(strsplit(opt$output, ",")[[1]])
outs <- unlist(lapply(outs, function(o) {
  if (tools::file_ext(o) == "") paste0(o, c(".pdf", ".png")) else o
}))
bad <- outs[!tolower(tools::file_ext(outs)) %in% c("pdf", "png", "svg")]
if (length(bad) > 0) stop("--output must end in .pdf, .png or .svg: ", paste(bad, collapse = ", "), call. = FALSE)
for (out in outs) {
  ggsave(out, plot = p, width = num(opt$width, "--width"), height = num(opt$height, "--height"),
         units = "in", dpi = 300)
  message("Plot saved as ", out)
}

if (!is.null(opt$table)) {
  tab <- pop_data
  if (!is.null(ind_data)) {
    tab$Individual <- NA
    tab <- rbind(tab, ind_data)
  }
  write.table(tab, opt$table, sep = "\t", quote = FALSE, row.names = FALSE)
  message("Table saved as ", opt$table)
}
