// SPDX-License-Identifier: GPL-2.0-or-later
/*
 * GridInit.cpp - Implementation of grid initialization
 * Copyright (C) 2024-2025 Max Luebke (University of Potsdam)
 */

#include "InitialList.hpp"

#include "PhreeqcMatrix.hpp"

#include <RInside.h>
#include <Rcpp/Function.h>
#include <Rcpp/vector/Matrix.h>
#include <Rcpp/vector/instantiation.h>
#include <fstream>
#include <iostream>
#include <map>
#include <regex>
#include <sstream>
#include <string>
#include <vector>

namespace poet {

static inline std::map<int, std::string>
replaceRawKeywordIDs(std::map<int, std::string> raws) {
  for (auto &raw : raws) {
    std::string &s = raw.second;
    // find at beginning of line '*_RAW' followed by a number and change this
    // number to 1
    std::regex re(R"((RAW\s+)(\d+))");
    s = std::regex_replace(s, re, "RAW 1");
  }

  return raws;
}

static std::string readFile(const std::string &path) {
  std::string string_rpath(PATH_MAX, '\0');

  if (realpath(path.c_str(), string_rpath.data()) == nullptr) {
    throw std::runtime_error("Failed to resolve the realpath to file " + path);
  }

  std::ifstream file(string_rpath);

  if (!file.is_open()) {
    throw std::runtime_error("Failed to open file: " + path);
  }

  std::stringstream buffer;
  buffer << file.rdbuf();

  return buffer.str();
}

static Rcpp::List expandGrid(const PhreeqcMatrix &pqc_mat,
                             const std::vector<int> unique_ids,
                             const Rcpp::IntegerMatrix &grid_def) {

  PhreeqcMatrix subset_pqc_mat = pqc_mat.subset(unique_ids);

  PhreeqcMatrix::STLExport phreeqc_mat =
      subset_pqc_mat.get(PhreeqcMatrix::VectorExportType::COLUMN_MAJOR);

  const std::size_t ncols = phreeqc_mat.names.size();
  const std::size_t nrows = phreeqc_mat.values.size() / ncols;

  Rcpp::NumericMatrix pqc_mat_R(nrows, ncols, phreeqc_mat.values.begin());
  Rcpp::colnames(pqc_mat_R) = Rcpp::wrap(phreeqc_mat.names);

  return Rcpp::Function("pqc_to_grid")(pqc_mat_R, grid_def);
}

// content of the PhreeqcMatrix, printed by poet_init --pqc-debug
static void printMatrixDebug(const PhreeqcMatrix &pqc_mat,
                             const std::vector<int> &unique_ids,
                             OptionalEssentials optional_essentials) {
  std::cout << "=== PhreeqcMatrix ===" << std::endl;
  printList("Optional essentials",
            optionalEssentialsToNames(optional_essentials));
  printList("Cell IDs in matrix", pqc_mat.getIds());
  printList("Solution names", pqc_mat.getSolutionNames());
  printList("Solution primaries", pqc_mat.getSolutionPrimaries());
  printList("Kinetics names", pqc_mat.getMatrixKinetics());
  printList("Equilibrium names", pqc_mat.getMatrixEquilibrium());
  printList("Mineral names", pqc_mat.getMatrixMinerals());
  printList("OutOnly names", pqc_mat.getMatrixOutOnly());
  printList("Transported names", pqc_mat.getMatrixTransported());
  printList("Unique grid IDs for subset", unique_ids);

  const PhreeqcMatrix subset_mat = pqc_mat.subset(unique_ids);
  printList("Subset cell IDs", subset_mat.getIds());
  printList("Subset transported names", subset_mat.getMatrixTransported());

  const auto exported =
      subset_mat.get(PhreeqcMatrix::VectorExportType::COLUMN_MAJOR, true);
  printList("Subset exported names", exported.names);

  const std::size_t ncols = exported.names.size();
  if (ncols > 0) {
    const std::size_t nrows = exported.values.size() / ncols;
    std::cout << "  Subset exported dimensions: " << nrows << " rows x "
              << ncols << " cols" << std::endl;
    for (std::size_t r = 0; r < nrows; ++r) {
      std::cout << "    Row " << r << ": ";
      for (std::size_t c = 0; c < ncols; ++c) {
        std::cout << exported.values[r + c * nrows]
                  << (c + 1 < ncols ? ", " : "");
      }
      std::cout << std::endl;
    }
  }
  std::cout << "=== End PhreeqcMatrix ===" << std::endl;
}

PhreeqcMatrix InitialList::prepareGrid(const Rcpp::List &grid_input) {
  // parse input values
  std::string script;
  std::string database;

  if (grid_input.containsElementNamed(
          GRID_MEMBER_STR(GridMembers::PQC_SCRIPT_FILE))) {

    script = readFile(Rcpp::as<std::string>(
        grid_input[GRID_MEMBER_STR(GridMembers::PQC_SCRIPT_FILE)]));
  } else {
    script = Rcpp::as<std::string>(
        grid_input[GRID_MEMBER_STR(GridMembers::PQC_SCRIPT_STRING)]);
  }

  if (grid_input.containsElementNamed(
          GRID_MEMBER_STR(GridMembers::PQC_DB_FILE))) {

    database = readFile(Rcpp::as<std::string>(
        grid_input[GRID_MEMBER_STR(GridMembers::PQC_DB_FILE)]));
  } else {
    database = Rcpp::as<std::string>(
        grid_input[GRID_MEMBER_STR(GridMembers::PQC_DB_STRING)]);
  }

  this->database = database;
  this->pqc_script = script;

  Rcpp::IntegerMatrix grid_def =
      grid_input[GRID_MEMBER_STR(GridMembers::GRID_DEF)];
  Rcpp::NumericVector grid_size =
      grid_input[GRID_MEMBER_STR(GridMembers::GRID_SIZE)];
  // Rcpp::NumericVector constant_cells = grid["constant_cells"].;

  this->n_rows = grid_def.nrow();
  this->n_cols = grid_def.ncol();

  this->s_x = grid_size[0];
  this->s_y = grid_size[1];

  this->dim = n_cols == 1 ? 1 : 2;

  if (this->n_cols > 1 && this->n_rows == 1) {
    throw std::runtime_error(
        "Dimensions of grid definition does not match the expected format "
        "(n_rows > 1, n_cols >= 1).");
  }

  if (this->dim != grid_size.size()) {
    throw std::runtime_error(
        "Dimensions of grid does not match the dimension of grid definition.");
  }

  if (this->s_y <= 0 || this->s_x <= 0) {
    throw std::runtime_error("Grid size must be positive.");
  }

  bool with_redox =
      grid_input.containsElementNamed(
          GRID_MEMBER_STR(GridMembers::PQC_WITH_REDOX))
          ? Rcpp::as<bool>(
                grid_input[GRID_MEMBER_STR(GridMembers::PQC_WITH_REDOX)])
          : false;

  bool with_h0_o0 =
      grid_input.containsElementNamed(
          GRID_MEMBER_STR(GridMembers::PQC_WITH_H0_O0))
          ? Rcpp::as<bool>(
                grid_input[GRID_MEMBER_STR(GridMembers::PQC_WITH_H0_O0)])
          : false;

  if (with_h0_o0 && !with_redox) {
    throw std::runtime_error(
        "Output of H(0) and O(0) can only be used with redox.");
  }

  this->with_h0_o0 = with_h0_o0;
  this->with_redox = with_redox;

  // optional columns of PHREEQC output besides H, O, Charge, tc, patm
  const char *oe_key = GRID_MEMBER_STR(GridMembers::PQC_OPTIONAL_ESSENTIALS);
  if (grid_input.containsElementNamed(oe_key)) {
    const SEXP oe_names = grid_input[oe_key];
    this->optional_essentials =
        Rf_isNull(oe_names)
            ? OptionalEssentials::None
            : optionalEssentialsFromNames(
                  Rcpp::as<std::vector<std::string>>(oe_names));
  }

  PhreeqcMatrix pqc_mat = PhreeqcMatrix(database, script, with_h0_o0,
                                        with_redox, this->optional_essentials);

  this->transport_names = pqc_mat.getMatrixTransported();

  Rcpp::Function unique_R("unique");
  Rcpp::Function sort_R("sort");

  std::vector<int> unique_ids = Rcpp::as<std::vector<int>>(
      unique_R(Rcpp::IntegerVector(grid_def.begin(), grid_def.end())));

  if (this->pqc_debug) {
    printMatrixDebug(pqc_mat, unique_ids, this->optional_essentials);
  }

  this->initial_grid = expandGrid(pqc_mat, unique_ids, grid_def);

  const auto pqc_raw_dumps = replaceRawKeywordIDs(pqc_mat.getDumpStringsPQI());

  for (const auto &id : unique_ids) {
    this->pqc_ids.push_back(id);
  }

  return pqc_mat;
  // this->phreeqc_mat = pqcScriptToGrid(phreeqc, R);
  // this->initial_grid = matToGrid(R, this->phreeqc_mat, grid_def);

  // const uint32_t solution_count = getSolutionCount(phreeqc,
  // this->initial_grid);

  // std::vector<std::string> colnames =
  //     Rcpp::as<std::vector<std::string>>(this->initial_grid.names());

  // this->transport_names = std::vector<std::string>(
  //     colnames.begin() + 1,
  //     colnames.begin() + 1 + solution_count); // skip ID

  // std::map<int, std::string> pqc_raw_dumps;

  // pqc_raw_dumps = replaceRawKeywordIDs(phreeqc->raw_dumps());

  // this->pqc_ids =
  //     Rcpp::as<std::vector<int>>(unique_R(this->initial_grid["ID"]));

  // for (const auto &id : this->pqc_ids) {
  //   this->pqc_scripts.push_back(pqc_raw_dumps[id]);
  //   // this->pqc_exchanger.push_back(phreeqc->getExchanger(id));
  //   // this->pqc_kinetics.push_back(phreeqc->getKineticsNames(id));
  //   // this->pqc_equilibrium.push_back(phreeqc->getEquilibriumNames(id));
  //   // this->pqc_surface_comps.push_back(phreeqc->getSurfaceCompNames(id));
  //   //
  //   this->pqc_surface_charges.push_back(phreeqc->getSurfaceChargeNames(id));
  // }
}

} // namespace poet
