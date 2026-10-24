## 2D radial U exchange benchmark: 200 x 200 cells, dx = dy = 0.01 m,
## D = 1e-9 m2/s. Constant boundary water (SOLUTION 2, U 1e-4) on the
## first bound_length cells of the N and W sides (top-left corner) and on
## the last bound_length cells of the S and E sides (bottom-right corner),
## closed elsewhere: two radial plumes from opposite corners.
## DHT and interpolation setup: see README.org

rows <- 200
cols <- 200

bound_length <- 4

grid_def <- matrix(1, nrow = rows, ncol = cols)

grid_setup <- list(
  pqc_in_file = "./radial_exch.pqi",
  pqc_db_file = "./PSINA_mdl.dat",
  pqc_with_redox = TRUE,      # U(4), U(5), U(6) as separate columns
  grid_def = grid_def,
  grid_size = c(cols, rows) * 0.01, # domain size [m]: 200 cells of 0.01 m
  constant_cells = c()
)

corner_def <- function(cells) {
  list(
    "type" = rep("constant", length(cells)),
    "sol_id" = rep(2, length(cells)),
    "cell" = cells
  )
}

diffusion_setup <- list(
  boundaries = list(
    "N" = corner_def(seq(1, bound_length)),
    "W" = corner_def(seq(1, bound_length)),
    "S" = corner_def(seq(cols - bound_length + 1, cols)),
    "E" = corner_def(seq(rows - bound_length + 1, rows))
  ),
  alpha_x = 1e-9,            # diffusion coefficient [m2/s]
  alpha_y = 1e-9
)

## DHT key: species and significant digits
dht_species <- c(
  "H" = 3,
  "O" = 3,
  "Charge" = 3,
  "Cl" = 4,
  "Na" = 4,
  "U(4)" = 3,
  "U(5)" = 3,
  "U(6)" = 4,
  "Exch_tot_Na" = 4,
  "Exch_tot_U" = 4
)

## Interpolation (PHT) key: coarser rounding of a subset of dht_species
pht_species <- c(
  "Na" = 3,
  "U(6)" = 2,
  "Exch_tot_U" = 2
)

chemistry_setup <- list(
  dht_species = dht_species,
  pht_species = pht_species
)

setup <- list(
  Grid = grid_setup,
  Diffusion = diffusion_setup,
  Chemistry = chemistry_setup
)
