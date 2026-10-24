## 365 days, dt = 1 day, field output at 23 steps only (100 x 100 runs
## evaluated by radial_exch_100_eval.R)
iterations <- 365
dt <- 86400

list(
    timesteps = rep(dt, iterations),
    store_result = TRUE,
    out_save = c(1, 5, 10, seq(20, 360, by = 20), 365)
)
