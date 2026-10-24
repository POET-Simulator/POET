## Template of a POET runtime script: the value of its last expression
## is a list with the options of the run.

iterations <- 20
dt <- 86400

list(
  ## length of each coupling step [s]; their number is the number of
  ## iterations (required)
  timesteps = rep(dt, iterations),
  ## write the field into out_dir: iter_00 (initial state), then the
  ## steps in out_save [TRUE]
  store_result = TRUE
  ## steps to write [every step]
  ## out_save = seq(5, iterations, by = 5)
)
