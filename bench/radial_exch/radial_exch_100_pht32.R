## radial_exch on a 100 x 100 grid with surrogates keyed on U and
## Exch_tot_U only and the interp_reconstruct hook, which rebuilds every
## output from the interpolated Exch_tot_U by stoichiometry. U as one
## column (pqc_with_redox = FALSE). PHT key U 3, Exch_tot_U 2 digits.
## Variants: radial_exch_100_pht43.R, radial_exch_100_pht33.R (only
## pht_species differs). Self-contained (poet_init cannot source another
## script): keep the three in sync. See README.org.

rows <- 100
cols <- 100

bound_length <- 4

grid_def <- matrix(1, nrow = rows, ncol = cols)

grid_setup <- list(
  pqc_in_file = "./radial_exch.pqi",
  pqc_db_file = "./PSINA_mdl.dat",
  pqc_with_redox = FALSE,     # total U in one column
  pqc_optional_essentials = c("pH", "MassH2O"),
  grid_def = grid_def,
  grid_size = c(cols, rows) * 0.01, # domain size [m]: 100 cells of 0.01 m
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

## DHT key: only U and Exch_tot_U discriminate a cell. Na (0.1 +- 3e-7)
## and Exch_tot_Na (= 0.1 - 2 Exch_tot_U) would give 5 and 1 distinct
## values at these digits, and the hook reconstructs them
dht_species <- c(
  "U" = 7,
  "Exch_tot_U" = 5
)

## Interpolation (PHT) key: coarser rounding of the same species
pht_species <- c(
  "U" = 3,
  "Exch_tot_U" = 2
)

## Called for every interpolated cell: only the interpolated Exch_tot_U is
## kept, everything else follows from the only exchange reaction
##   2 ExchNa + UO2+2 = Exch2UO2 + 2 Na+
## with extent dU = sorbed U gained in the step:
##   U -dU, Na +2 dU, O -2 dU (UO2 leaves the solution),
##   Exch_tot_U +dU, Exch_tot_Na -2 dU, Exch_tot_O +2 dU;
## H, Cl, Charge (UO2+2 out, 2 Na+ in) and the site total Exch unchanged.
## pH, pe, Exch_la are not given by the stoichiometry: they stay as in
## result, i.e. the input (they are not interpolated)
interp_reconstruct <- function(input, result) {
  out <- result
  dU <- result["Exch_tot_U"] - input["Exch_tot_U"]
  out["U"]           <- input["U"] - dU
  out["Na"]          <- input["Na"] + 2 * dU
  out["O"]           <- input["O"] - 2 * dU
  out["H"]           <- input["H"]
  out["Cl"]          <- input["Cl"]
  out["Charge"]      <- input["Charge"]
  out["Exch_tot_Na"] <- input["Exch_tot_Na"] - 2 * dU
  out["Exch_tot_O"]  <- input["Exch_tot_O"] + 2 * dU
  out
}

chemistry_setup <- list(
  dht_species = dht_species,
  pht_species = pht_species,
  hooks = list(
    interp_reconstruct = interp_reconstruct
  )
)

setup <- list(
  Grid = grid_setup,
  Diffusion = diffusion_setup,
  Chemistry = chemistry_setup
)
