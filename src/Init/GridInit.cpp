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

  using OE = PhreeqcMatrix::OptionalEssentials;

  PhreeqcMatrix pqc_mat =
      PhreeqcMatrix(database, script, with_h0_o0, with_redox, OE::pH | OE::pe);

  std::cout << "=== PhreeqcMatrix constructed (OptionalEssentials::pH | pe) ===" << std::endl;
  {
    const auto all_ids = pqc_mat.getIds();
    std::cout << "  Cell IDs in matrix: [";
    for (std::size_t i = 0; i < all_ids.size(); ++i) {
      std::cout << all_ids[i];
      if (i + 1 < all_ids.size()) std::cout << ", ";
    }
    std::cout << "]" << std::endl;

    const auto sol_names = pqc_mat.getSolutionNames();
    std::cout << "  Solution names (" << sol_names.size() << "): [";
    for (std::size_t i = 0; i < sol_names.size(); ++i) {
      std::cout << sol_names[i];
      if (i + 1 < sol_names.size()) std::cout << ", ";
    }
    std::cout << "]" << std::endl;

    const auto sol_prim = pqc_mat.getSolutionPrimaries();
    std::cout << "  Solution primaries (" << sol_prim.size() << "): [";
    for (std::size_t i = 0; i < sol_prim.size(); ++i) {
      std::cout << sol_prim[i];
      if (i + 1 < sol_prim.size()) std::cout << ", ";
    }
    std::cout << "]" << std::endl;

    const auto kin_names = pqc_mat.getMatrixKinetics();
    std::cout << "  Kinetics names (" << kin_names.size() << "): [";
    for (std::size_t i = 0; i < kin_names.size(); ++i) {
      std::cout << kin_names[i];
      if (i + 1 < kin_names.size()) std::cout << ", ";
    }
    std::cout << "]" << std::endl;

    const auto eq_names = pqc_mat.getMatrixEquilibrium();
    std::cout << "  Equilibrium names (" << eq_names.size() << "): [";
    for (std::size_t i = 0; i < eq_names.size(); ++i) {
      std::cout << eq_names[i];
      if (i + 1 < eq_names.size()) std::cout << ", ";
    }
    std::cout << "]" << std::endl;

    const auto min_names = pqc_mat.getMatrixMinerals();
    std::cout << "  Mineral names (" << min_names.size() << "): [";
    for (std::size_t i = 0; i < min_names.size(); ++i) {
      std::cout << min_names[i];
      if (i + 1 < min_names.size()) std::cout << ", ";
    }
    std::cout << "]" << std::endl;

    const auto out_only = pqc_mat.getMatrixOutOnly();
    std::cout << "  OutOnly names (" << out_only.size() << "): [";
    for (std::size_t i = 0; i < out_only.size(); ++i) {
      std::cout << out_only[i];
      if (i + 1 < out_only.size()) std::cout << ", ";
    }
    std::cout << "]" << std::endl;
  }

  this->transport_names = pqc_mat.getMatrixTransported();
  std::cout << "  Transported names (" << this->transport_names.size() << "): [";
  for (std::size_t i = 0; i < this->transport_names.size(); ++i) {
    std::cout << this->transport_names[i];
    if (i + 1 < this->transport_names.size()) std::cout << ", ";
  }
  std::cout << "]" << std::endl;

  Rcpp::Function unique_R("unique");
  Rcpp::Function sort_R("sort");

  std::vector<int> unique_ids = Rcpp::as<std::vector<int>>(
      unique_R(Rcpp::IntegerVector(grid_def.begin(), grid_def.end())));

  std::cout << "  Unique grid IDs for subset (" << unique_ids.size() << "): [";
  for (std::size_t i = 0; i < unique_ids.size(); ++i) {
    std::cout << unique_ids[i];
    if (i + 1 < unique_ids.size()) std::cout << ", ";
  }
  std::cout << "]" << std::endl;

  {
    PhreeqcMatrix subset_mat = pqc_mat.subset(unique_ids);
    const auto sub_ids = subset_mat.getIds();
    std::cout << "  Subset cell IDs (" << sub_ids.size() << "): [";
    for (std::size_t i = 0; i < sub_ids.size(); ++i) {
      std::cout << sub_ids[i];
      if (i + 1 < sub_ids.size()) std::cout << ", ";
    }
    std::cout << "]" << std::endl;

    const auto sub_transported = subset_mat.getMatrixTransported();
    std::cout << "  Subset transported names (" << sub_transported.size() << "): [";
    for (std::size_t i = 0; i < sub_transported.size(); ++i) {
      std::cout << sub_transported[i];
      if (i + 1 < sub_transported.size()) std::cout << ", ";
    }
    std::cout << "]" << std::endl;

    auto exported = subset_mat.get(PhreeqcMatrix::VectorExportType::COLUMN_MAJOR, true);
    std::cout << "  Subset exported names (" << exported.names.size() << "): [";
    for (std::size_t i = 0; i < exported.names.size(); ++i) {
      std::cout << exported.names[i];
      if (i + 1 < exported.names.size()) std::cout << ", ";
    }
    std::cout << "]" << std::endl;
    const std::size_t ncols = exported.names.size();
    if (ncols > 0) {
      const std::size_t nrows = exported.values.size() / ncols;
      std::cout << "  Subset exported dimensions: " << nrows << " rows x " << ncols << " cols" << std::endl;
      for (std::size_t r = 0; r < nrows; ++r) {
        std::cout << "    Row " << r << ": ";
        for (std::size_t c = 0; c < ncols; ++c) {
          std::cout << exported.values[r + c * nrows];
          if (c + 1 < ncols) std::cout << ", ";
        }
        std::cout << std::endl;
      }
    }
  }
  std::cout << "=== End PhreeqcMatrix debug output ===" << std::endl;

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
