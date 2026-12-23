#!/usr/bin/env Rscript
# Figure 3 | Cyber Seeding | original data: Supplemental Table S5 (2026-12-17)
# Dependencies: base R only (R >= 4.0 recommended).
# Usage: Rscript plot_figure3.R Figure3_Table_S5.tsv results [--paired-lines] [--box-width=0.14] [--adjusted-labels]
options(stringsAsFactors = FALSE, digits = 15)
args <- commandArgs(trailingOnly = TRUE)
usage <- function() cat("Usage: Rscript plot_figure3.R INPUT.tsv OUTPUT_DIR [--paired-lines] [--box-width=0.14] [--adjusted-labels]\n")
if ("--help" %in% args || length(args) < 2L) {
  usage()
  quit(status = if ("--help" %in% args) 0L else 1L)
}
input <- args[1]; outdir <- args[2]
opts <- args[-c(1, 2)]
if (any(!grepl("^--(paired-lines|adjusted-labels|box-width=[0-9.]+)$", opts))) stop("Unknown option; run --help.")
paired_lines <- "--paired-lines" %in% opts
adjusted_labels <- "--adjusted-labels" %in% opts
bw <- grep("^--box-width=", opts, value = TRUE)
if (length(bw) > 1L) stop("Specify --box-width once.")
box_width <- if (length(bw)) as.numeric(sub("^--box-width=", "", bw)) else 0.14
if (!is.finite(box_width) || box_width <= 0 || box_width >= 0.33) stop("Box width must be >0 and <0.33.")
if (!file.exists(input)) stop("Input file does not exist: ", input)
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
tasks <- c("T1","T2","T3","T4")
task_names <- c("Data upload","Model training","Hybrid prediction","Multi-trait ranking")
names(task_names) <- tasks
d <- if (grepl("\\.csv$", input, ignore.case = TRUE)) read.csv(input, check.names = FALSE) else read.delim(input, check.names = FALSE)
needed <- c("ID","Interface",tasks)
if (!all(needed %in% names(d))) stop("Required columns: ", paste(needed, collapse = ", "))
d <- d[, needed]
d$ID <- trimws(as.character(d$ID))
d$Interface <- trimws(as.character(d$Interface))
if (anyNA(d$ID) || any(d$ID == "")) stop("Missing participant ID.")
if (anyNA(d$Interface) || !all(d$Interface %in% c("Web","CLI"))) stop("Interface must be Web or CLI.")
if (anyDuplicated(d[c("ID","Interface")])) stop("Duplicate ID/Interface combination.")
for (t in tasks) {
  d[[t]] <- suppressWarnings(as.numeric(d[[t]]))
  if (any(!is.finite(d[[t]]) | d[[t]] <= 0)) stop("Missing, nonnumeric or nonpositive time in ", t, ".")
}
web <- d[d$Interface == "Web", ]; cli <- d[d$Interface == "CLI", ]
if (!setequal(web$ID, cli$ID) || nrow(web) < 2L) stop("Each ID must have one matched Web/CLI record; at least two pairs required.")
web <- web[order(web$ID), ]; cli <- cli[match(web$ID, cli$ID), ]
stopifnot(identical(web$ID, cli$ID))
n <- nrow(web)

# Exact two-sided signed-rank test on paired CLI minus Web differences.
# For the original data (no zero differences or tied absolute ranks), use wilcox.test.
# Custom datasets containing zeros/ties: condition on nonzero absolute ranks and
# enumerate all sign assignments (up to 20 nonzero pairs); zero differences omitted.
signed_rank <- function(delta) {
  delta <- round(delta, 10)
  nz <- delta[delta != 0]
  m <- length(nz)
  if (!m) return(list(W = 0, p = 1, n_nonzero = 0, method = "All differences zero"))
  r <- rank(abs(nz), ties.method = "average")
  W <- sum(r[nz > 0])
  if (m == length(delta) && !anyDuplicated(abs(nz)) && m < 50L) {
    z <- wilcox.test(delta, mu = 0, alternative = "two.sided", exact = TRUE, correct = FALSE)
    return(list(W = unname(z$statistic), p = z$p.value, n_nonzero = m,
                method = "Exact Wilcoxon signed-rank"))
  }
  if (m > 20L) stop("Exact enumeration for ties/zeros supports at most 20 nonzero pairs.")
  null <- Reduce(function(v, x) c(v, v + x), r, init = 0)
  p <- mean(abs(null - sum(r)/2) >= abs(W - sum(r)/2) - 1e-10)
  list(W = W, p = p, n_nonzero = m,
       method = "Exact conditional signed-rank (sign enumeration)")
}

paired <- do.call(rbind, lapply(tasks, function(t) data.frame(
  ID = web$ID, Task = t, Web_s = web[[t]], CLI_s = cli[[t]],
  Saving_s = cli[[t]] - web[[t]], CLI_over_Web = cli[[t]] / web[[t]])))
stats <- do.call(rbind, lapply(tasks, function(t) {
  w <- web[[t]]; c <- cli[[t]]; delta <- c-w; test <- signed_rank(delta)
  data.frame(Task=t, Task_name=unname(task_names[t]), N_pairs=n,
    N_Web_faster=sum(delta>0), Web_mean_s=mean(w), Web_SD_s=sd(w),
    Web_median_s=median(w), Web_Q1_s=quantile(w, .25, names=FALSE),
    Web_Q3_s=quantile(w, .75, names=FALSE),
    CLI_mean_s=mean(c), CLI_SD_s=sd(c), CLI_median_s=median(c),
    CLI_Q1_s=quantile(c, .25, names=FALSE), CLI_Q3_s=quantile(c, .75, names=FALSE),
    Mean_saving_s=mean(delta), Ratio_mean_CLI_to_Web=mean(c)/mean(w),
    Time_reduction_pct=100*(1-mean(w)/mean(c)),
    W_positive=test$W, N_nonzero=test$n_nonzero, P_raw=test$p, Test=test$method)
}))
stats$P_Holm <- p.adjust(stats$P_raw, method="holm")
stats$Raw_P_lt_0.05 <- stats$P_raw < 0.05
stats$Holm_P_lt_0.05 <- stats$P_Holm < 0.05
w_tot <- rowSums(web[tasks]); c_tot <- rowSums(cli[tasks])
totals <- data.frame(ID=web$ID, Web_total_s=w_tot, CLI_total_s=c_tot,
                     Saving_s=c_tot-w_tot, CLI_over_Web=c_tot/w_tot)
cumulative <- data.frame(N_pairs=n, Web_mean_min=mean(w_tot)/60, Web_SD_min=sd(w_tot)/60,
                         CLI_mean_min=mean(c_tot)/60, CLI_SD_min=sd(c_tot)/60,
                         Mean_saving_min=mean(c_tot-w_tot)/60,
                         Ratio_mean_CLI_to_Web=mean(c_tot)/mean(w_tot),
                         Time_reduction_pct=100*(1-mean(w_tot)/mean(c_tot)))
write_tsv <- function(x, name) write.table(x, file.path(outdir,name), sep="\t", row.names=FALSE, quote=FALSE)
write_tsv(paired, "Figure3_paired_data.tsv")
write_tsv(stats, "Figure3_task_statistics.tsv")
write_tsv(totals, "Figure3_participant_totals.tsv")
write_tsv(cumulative, "Figure3_cumulative_summary.tsv")

# Compute all box statistics on the untransformed seconds (type-7 quantiles).
# Log axis affects drawing only; never calculate quartiles on log(time).
box_stats <- function(x) {
  q <- quantile(x, c(.25,.5,.75), names=FALSE, type=7)
  iqr <- q[3] - q[1]
  inside <- x[x >= q[1] - 1.5*iqr & x <= q[3] + 1.5*iqr]
  c(lower=min(inside), q1=q[1], median=q[2], q3=q[3], upper=max(inside))
}
box_table <- do.call(rbind, lapply(tasks, function(t)
  do.call(rbind, lapply(c("Web","CLI"), function(method) {
    b <- box_stats(if (method=="Web") web[[t]] else cli[[t]])
    data.frame(Task=t, Interface=method, as.list(b))
  }))))
write_tsv(box_table, "Figure3_boxplot_statistics.tsv")

palette <- c(Web="#176B91", CLI="#BC592B")
fills <- c(Web="#D9EDF4", CLI="#F8E4D8")
axis_col <- "#414A54"; ink <- "#23303C"; grid_col <- "#E6E9EC"
offset <- .17
all_times <- as.matrix(d[tasks])
bottom <- min(all_times)/1.32
bracket <- max(all_times)*1.28
ylim <- c(bottom, bracket*2.15)
candidate_ticks <- sort(as.vector(outer(c(1, 3), 10^seq(floor(log10(bottom))-1, ceiling(log10(ylim[2]))+1))))
ticks <- candidate_ticks[candidate_ticks >= ylim[1] & candidate_ticks <= bracket]
# Deterministic horizontal offsets: all individuals shown once.
jitter <- seq(-box_width*.38, box_width*.38, length.out=n)
format_p <- function(p) format(p, digits=6, scientific=FALSE, trim=TRUE)
plot_figure <- function() {
  par(mar=c(5.3, 5.0, 2.4, 1.0), mgp=c(3.0, .65, 0), tcl=-.24,
      family="sans", las=1, xpd=FALSE, lend="butt", col.axis=axis_col, col.lab=ink)
  plot(NA, xlim=c(.49,4.51), ylim=ylim, log="y", type="n",
       xaxt="n", yaxt="n", xlab="", ylab="", bty="n", xaxs="i", yaxs="i")
  abline(h=ticks, col=grid_col, lwd=.65)
  axis(2, at=ticks, labels=format(ticks, scientific=FALSE, trim=TRUE),
       las=1, cex.axis=.82, col=axis_col, col.ticks=axis_col, lwd=.75)
  axis(1, at=1:4, labels=paste(tasks,task_names,sep="\n"),
       tick=FALSE, cex.axis=.86, col.axis=ink, line=0)
  segments(.49, ylim[1], 4.51, ylim[1], col=axis_col, lwd=.75)
  mtext("Configuration and submission time (s)", side=2, line=3.45, las=0, cex=.94, col=ink)
  for (i in seq_along(tasks)) {
    t <- tasks[i]; xw <- i-offset; xc <- i+offset
    if (paired_lines) segments(xw+jitter, web[[t]], xc+jitter, cli[[t]], col=adjustcolor("#89929A", .45), lwd=.65)
    for (method in c("Web","CLI")) {
      x <- if(method=="Web") xw else xc
      y <- if(method=="Web") web[[t]] else cli[[t]]
      b <- box_stats(y); co <- palette[method]
      segments(x,b["lower"],x,b["q1"],col=co,lwd=1.05)
      segments(x,b["q3"],x,b["upper"],col=co,lwd=1.05)
      segments(x-box_width*.28,b["lower"],x+box_width*.28,b["lower"],col=co,lwd=1.05)
      segments(x-box_width*.28,b["upper"],x+box_width*.28,b["upper"],col=co,lwd=1.05)
      rect(x-box_width/2,b["q1"],x+box_width/2,b["q3"],col=fills[method],border=co,lwd=1.05)
      segments(x-box_width/2,b["median"],x+box_width/2,b["median"],col=co,lwd=1.5)
      points(x+jitter,y,pch=21,bg=co,col="white",lwd=.65,cex=.85)
    }
    segments(xw,bracket/1.12,xw,bracket,col=axis_col,lwd=.75)
    segments(xw,bracket,xc,bracket,col=axis_col,lwd=.75)
    segments(xc,bracket,xc,bracket/1.12,col=axis_col,lwd=.75)
    label <- if (adjusted_labels) paste0("Holm P = ",format_p(stats$P_Holm[i])) else paste0("Raw P = ",format_p(stats$P_raw[i]))
    text(i, bracket*1.18, label, cex=.77, col=ink)
    # CLI-to-Web ratio of arithmetic means.
    text(i, bracket*1.48, paste0(sprintf("%.2f", stats$Ratio_mean_CLI_to_Web[i]), "\u00d7"), font=2, cex=1.12, col=ink)
  }
  # Legend in top margin, outside plotting area.
  legend("topright", inset=c(0,-.11), xpd=NA, legend=c("Web","CLI"),
         pch=21, pt.bg=unname(palette), col=unname(palette), pt.cex=1,
         horiz=TRUE, bty="n", cex=.9, text.col=ink, x.intersp=.65)
  note <- if (adjusted_labels) "Two-sided exact paired Wilcoxon tests; Holm adjustment across four tasks." else
    "Two-sided exact paired Wilcoxon tests; raw P values shown. Holm adjustment across four tasks."
  mtext(note, side=1, line=4.2, cex=.66, col=axis_col)
}
pdf_path <- file.path(outdir, "Figure3_redrawn.pdf")
png_path <- file.path(outdir, "Figure3_redrawn_600dpi.png")
grDevices::pdf(pdf_path, width=8.4, height=4.6, family="Helvetica", useDingbats=FALSE)
plot_figure()
dev.off()
grDevices::png(png_path, width=8.4, height=4.6, units="in", res=600, bg="white",
               type=if(capabilities("cairo")) "cairo" else getOption("bitmapType"))
plot_figure()
dev.off()

writeLines(capture.output(sessionInfo()), file.path(outdir, "R_sessionInfo.txt"))
print(stats[,c("Task","N_pairs","N_Web_faster","Web_mean_s","CLI_mean_s","Mean_saving_s","Ratio_mean_CLI_to_Web","P_raw","P_Holm")], row.names=FALSE)
print(cumulative, row.names=FALSE)
cat("Completed:", normalizePath(outdir), "\n")
