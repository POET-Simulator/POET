## Evaluation of the 100 x 100 runs (radial_exch_100_*.R, 365 steps,
## --dht --interp --interp-min 4, hook interp_reconstruct) against plain
## PHREEQC, interactive. Run the commands of README.org in the build
## directory <build>/bench/radial_exch first:
##   radial_exch_100_res:   PHREEQC only
##   radial_exch_100_pht43: pht_species U = 4, Exch_tot_U = 3
##   radial_exch_100_pht33: pht_species U = 3, Exch_tot_U = 3
##   radial_exch_100_pht32: pht_species U = 3, Exch_tot_U = 2

library(PoetUtils)

## Directory holding the output directories of the runs
base <- "."
runs <- c(plain = "radial_exch_100_res", pht43 = "radial_exch_100_pht43",
          pht33 = "radial_exch_100_pht33", pht32 = "radial_exch_100_pht32")
surr <- c("pht43", "pht33", "pht32")
n    <- 100

## Variables to compare: the two keys and the reconstructed ones
vars <- c("U", "Exch_tot_U", "Na", "Exch_tot_Na")

## Final state of each run
fin <- lapply(runs, function(r) ReadRObj(file.path(base, r, "iter_365.qs2"))$C)

## Scatter plots surrogate vs PHREEQC, with RMSE, MAPE, RRMSE, RmaxRMSE
ScatterPlotsMeasure(fin$plain, fin$pht43, which = vars,
                    mainprefix = "PHT U4/ExU3:",
                    pcol = 2, xlab = "PHREEQC",
                    ylab = "DHT + interp",
                    pch = 4, cex = 0.3, cex.main = 2)

ScatterPlotsMeasure(fin$plain, fin$pht33, which = vars,
                    mainprefix = "PHT U3/ExU3:",
                    pcol = 2, xlab = "PHREEQC",
                    ylab = "DHT + interp",
                    pch = 4, cex = 0.3, cex.main = 2,
                    cex.axis = 2, cex.lab = 2)

ScatterPlotsMeasure(fin$plain, fin$pht32, which = vars,
                    mainprefix = "PHT U3/ExU2:",
                    pcol = 2, xlab = "PHREEQC",
                    ylab = "DHT + interp",
                    pch = 4, cex = 0.3, cex.main = 2,
                    cex.axis = 2, cex.lab = 2)

## pH is neither interpolated nor reconstructed: interpolated cells keep
## their input pH
ScatterPlotsMeasure(fin$plain, fin$pht43, which = "pH", pcol = NULL,
                    mainprefix = "PHT U4/ExU3:", xlab = "PHREEQC",
                    ylab = "DHT + interp", pch = 4, cex = 0.3)

## Relative error of a variable, on the cells reached by the U front
RelErr <- function(x, ref, v, thr = 2e-8) {
    m <- ref$U > thr
    abs(x[[v]][m] - ref[[v]][m]) / abs(ref[[v]][m])
}

## Error growth over the saved steps (out_save of radial_exch_100_rt.R):
## median and max of Exch_tot_U
steps <- c(1, 5, 10, seq(20, 360, by = 20), 365)
ReadStep <- function(r, i) ReadRObj(file.path(base, runs[[r]], sprintf("iter_%03d.qs2", i)))$C

errt <- lapply(steps, function(i) {
    ref <- ReadStep("plain", i)
    sapply(surr, function(r) {
        e <- RelErr(ReadStep(r, i), ref, "Exch_tot_U")
        c(med = median(e), max = max(e))
    })
})
med <- t(sapply(errt, function(e) e["med", ]))
mx  <- t(sapply(errt, function(e) e["max", ]))

par(mfrow = c(1, 1))
cols <- c("blue", "darkgreen", "red")
matplot(steps, cbind(med, mx), type = "l", log = "y", lty = rep(1:2, each = 3),
        col = cols, lwd = 2, xlab = "step",
        ylab = "relative error of Exch_tot_U", main = "Error growth vs PHREEQC")
legend("bottomright", lty = rep(1:2, each = 3), col = cols, lwd = 2, bty = "n",
       legend = c(paste(surr, "median"), paste(surr, "max")))

## Where the errors are: log10 relative error of Exch_tot_U at step 365,
## same colour breaks for all runs (PlotField makes its own layout with
## the scale, one field per page)
for (r in surr) {
    e <- abs(fin[[r]]$Exch_tot_U - fin$plain$Exch_tot_U) / fin$plain$Exch_tot_U
    ## PlotField leaves the narrow margins of its scale behind
    par(mar = c(5, 4, 4, 2) + 0.1)
    PlotField(log10(pmax(e, 1e-8)), cols = n, rows = n, contour = FALSE,
              breaks = seq(-8, -0.5, by = 0.5),
              main = paste(r, ": log10 rel. error Exch_tot_U, step 365"))
}
par(mfrow = c(1, 1), mar = c(5, 4, 4, 2) + 0.1)

## How the cells were handled, and speed
Counts <- function(r) {
    ch <- ReadRObj(file.path(base, runs[[r]], "timings.qs2"))$chemistry
    c(dht = sum(ch$dht_hits), interp = sum(ch$interp_calls),
      cached = sum(ch$interp_cached), simtime = ch$simtime)
}

cnt <- sapply(surr, Counts)
cnt
round(100 * cnt[c("dht", "interp"), ] / (365 * n^2), 1)   ## % of cell updates

ReadRObj(file.path(base, runs[["plain"]], "timings.qs2"))$chemistry$simtime
