## Template of a POET setup script: every option read by POET, the
## optional ones commented out with their default. Runnable as is: a
## small 2D version of bench/radial_exch (U exchange on a Na
## exchanger, constant boundary water in two opposite corners).
##
## Prepare and run (from this directory, 1 master + 4 workers):
##   poet_init -n template template.R
##   mpirun -np 5 poet [options] template_rt.R template.qs2 out_template
##
## poet_init options:
##   -n, --name NAME   output file without extension (default: script name)
##   -s, --setwd       resolve relative paths from the script's directory
##   -r, --rds / -q, --qs   write .rds / .qs instead of .qs2
##   --pqc-debug       print the PhreeqcMatrix (IDs, names, values)
##
## poet options (defaults in brackets):
##   -w, --work-package-size N   cells per work package sent to a worker [32]
##   -P, --progress              progress bar
##   --dht                       DHT: reuse PHREEQC results of identical
##                               (rounded) cell states; needs dht_species
##   --dht-size MB               DHT size per worker [1500]
##   --dht-snaps 0|1|2           write the DHT (and PHT) to out_dir/iter_NN.dht:
##                               0 never, 1 at the end, 2 after every step [0]
##   --interp                    interpolation of the DHT results (needs --dht)
##   --interp-size MB            PHT size per worker [100]
##   --interp-min N              neighbours needed to interpolate [5]
##   --interp-bucket-entries N   neighbours stored per PHT bucket [20]
##   --ai-surrogate              AI surrogate (needs ai_surrogate_input_script)
##   --rds / --qs                write the results as .rds / .qs [.qs2]
##   --pqc-debug                 print the PhreeqcMatrix of every worker
##
## The script must define the list "setup" with the blocks Grid,
## Diffusion and Chemistry. Everything else in it (helper variables,
## functions) is only used while poet_init runs, except the hooks.

rows <- 50
cols <- 50

## Grid: chemistry of the cells and geometry
grid_setup <- list(
  ## PHREEQC input: SOLUTION, EXCHANGE, EQUILIBRIUM_PHASES, KINETICS,
  ## SURFACE ... blocks, numbered; the numbers are the cell IDs of grid_def
  pqc_in_file = "../radial_exch/radial_exch.pqi",
  ## pqc_in_string = "SOLUTION 1\n ...",   # instead of pqc_in_file
  pqc_db_file = "../radial_exch/PSINA_mdl.dat",
  ## pqc_db_string = "...",                # instead of pqc_db_file
  ## redox states as separate columns, e.g. U(4), U(5), U(6) [FALSE]
  pqc_with_redox = TRUE,
  ## also H(0) and O(0) as columns, needs pqc_with_redox = TRUE [FALSE]
  ## pqc_with_h0_o0 = FALSE,
  ## optional columns besides H, O, Charge, tc, patm (always present):
  ## any of "SolVol", "pH", "pe", "MassH2O", "Viscosity", "Density";
  ## c() for none [c("pH", "pe")]
  ## pqc_optional_essentials = c("pH", "pe"),
  ## cell IDs: matrix rows x cols of the PHREEQC block numbers; a 1D
  ## column is a matrix with ncol = 1 (and grid_size of length 1)
  grid_def = matrix(1, nrow = rows, ncol = cols),
  ## domain size [m]: c(x, y) = c(along the columns, along the rows)
  grid_size = c(cols, rows) * 0.01
  ## not read by POET in this version:
  ## constant_cells = c(),
  ## porosity = 1
)

## A boundary side: the cells (1-based, along the side) of type
## "constant" (concentrations of PHREEQC solution sol_id) or "closed"
## (no flux; also every cell not listed)
side_def <- function(cells, type = "constant", sol_id = 2) {
  list(
    "type" = rep(type, length(cells)),
    "sol_id" = rep(sol_id, length(cells)),
    "cell" = cells
  )
}

## Diffusion: transport of all solution components
diffusion_setup <- list(
  ## sides N, S (cells 1..cols) and E, W (cells 1..rows); missing sides
  ## are closed [all closed]
  boundaries = list(
    "N" = side_def(1:4),
    "W" = side_def(1:4),
    "S" = side_def((cols - 3):cols),
    "E" = side_def((rows - 3):rows)
  ),
  ## cells inside the domain kept at the concentrations of a solution
  ## (row, col 1-based) [none]
  ## inner_boundaries = list(row = c(25), col = c(25), sol_id = c(2)),
  ## diffusion coefficients [m2/s]: a number, a rows x cols matrix, or a
  ## named list with one of those per transported species
  alpha_x = 1e-9,
  alpha_y = 1e-9
)

## DHT key: species of the cell state and significant digits to which
## they are rounded; their order is the order of the key (see interp_pre).
## Required with --dht.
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

## Interpolation (PHT) key: a subset of dht_species, coarser rounding.
## Only the PHT key selects the candidate neighbours; the distance of the
## inverse distance weighting uses all dht_species, and only dht_species
## are interpolated: the other outputs keep their input values.
## [all dht_species, 2 digits less]
pht_species <- c(
  "Na" = 3,
  "U(6)" = 2,
  "Exch_tot_U" = 2
)

## Hooks: R functions called by the workers for every single cell. They
## run where the variables of this script do not exist, so they must be
## self-contained, and they are called up to millions of times: keep
## them cheap (vectors and matrices, no data.frame).

## Before writing a PHREEQC result into the DHT. old, new: named
## vectors of the cell before and after the chemistry. TRUE = do not
## store it.
dht_fill <- function(old, new) {
  any(new[c("U(4)", "U(5)", "U(6)")] < 0)
}

## Custom DHT key computed from the cell (named vector): one value per
## dht_species, in their order, then rounded as given in dht_species.
dht_fuzz <- function(input) {
  input[c("H", "O", "Charge", "Cl", "Na", "U(4)", "U(5)", "U(6)",
          "Exch_tot_Na", "Exch_tot_U")]
}

## Before interpolating a cell. to_interp: named vector of the cell;
## data_set: list of the neighbours' keys, unnamed vectors in the order
## of dht_species. Returns the indices (1-based) of the neighbours to
## drop, in DECREASING order (they are removed one after the other).
## Useful where a mineral is completely consumed or starts to precipitate:
## drop neighbours where it is absent while present in the cell, or vice
## versa. Here only the pattern (column 10 = Exch_tot_U, which never
## reaches 0 in this chemistry).
interp_pre <- function(to_interp, data_set) {
  keys <- do.call(rbind, data_set)
  same <- (keys[, 10] == 0) == (to_interp["Exch_tot_U"] == 0)
  rev(which(!same))
}

## After interpolating a cell. result: named vector. TRUE = discard and
## compute the cell with PHREEQC.
interp_post <- function(result) {
  any(result[c("U(6)", "Exch_tot_U")] < 0)
}

## Chemistry: surrogates of PHREEQC
chemistry_setup <- list(
  dht_species = dht_species,
  pht_species = pht_species
  ## cell IDs always computed by PHREEQC, no DHT nor interpolation [none]
  ## surrogate_exclude_ids = c(3),
  ## R script defining the AI surrogate (for --ai-surrogate), e.g.
  ## bench/barite/barite_50ai_surr_mdl.R [none]
  ## ai_surrogate_input_script = "./ai_surrogate.R",
  ## any of the hooks above [none]
  ## hooks = list(
  ##   dht_fill = dht_fill,
  ##   dht_fuzz = dht_fuzz,
  ##   interp_pre = interp_pre,
  ##   interp_post = interp_post
  ## )
)

setup <- list(
  Grid = grid_setup,
  Diffusion = diffusion_setup,
  Chemistry = chemistry_setup
)
