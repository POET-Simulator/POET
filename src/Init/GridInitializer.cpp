#include "GridInitializer.hpp"

#include <filesystem>
#include <fstream>
#include <set>
#include <sstream>
#include <stdexcept>
#include <unordered_map>

namespace poet {

static std::string readFileContents(const std::string &path_str) {
  std::error_code ec;
  std::filesystem::path canonical_path = std::filesystem::canonical(path_str, ec);
  if (ec) {
    throw std::runtime_error("GridInitializer: Failed to resolve path '" + path_str + "': " + ec.message());
  }

  std::ifstream file(canonical_path);
  if (!file.is_open()) {
    throw std::runtime_error("GridInitializer: Failed to open file: " + canonical_path.string());
  }

  std::stringstream buffer;
  buffer << file.rdbuf();
  return buffer.str();
}

Field GridInitializer::expandGridNative(const PhreeqcMatrix &pqc_mat,
                                        const std::vector<int> &unique_ids,
                                        const Rcpp::IntegerMatrix &grid_def,
                                        std::uint32_t n_rows,
                                        std::uint32_t n_cols) {
  PhreeqcMatrix subset_pqc_mat = pqc_mat.subset(unique_ids);
  PhreeqcMatrix::STLExport exported =
      subset_pqc_mat.get(PhreeqcMatrix::VectorExportType::ROW_MAJOR, true);

  const std::size_t ncols = exported.names.size();
  if (ncols == 0) {
    throw std::runtime_error("GridInitializer: PhreeqcMatrix contains no columns to expand.");
  }

  std::unordered_map<int, std::size_t> id_to_row;
  for (std::size_t r = 0; r < unique_ids.size(); ++r) {
    id_to_row[unique_ids[r]] = r;
  }

  const std::uint32_t total_cells = n_rows * n_cols;
  Field field(total_cells);

  for (std::size_t c = 0; c < ncols; ++c) {
    const std::string &col_name = exported.names[c];
    std::vector<double> col_data(total_cells);

    std::size_t cell_idx = 0;
    for (std::uint32_t r = 0; r < n_rows; ++r) {
      for (std::uint32_t col = 0; col < n_cols; ++col) {
        int id = grid_def(r, col);
        auto it = id_to_row.find(id);
        if (it == id_to_row.end()) {
          throw std::runtime_error("GridInitializer: Cell ID " + std::to_string(id) + " not found in PhreeqcMatrix");
        }
        col_data[cell_idx++] = exported.values[it->second * ncols + c];
      }
    }

    field[col_name] = std::move(col_data);
  }

  return field;
}

GridInitResult GridInitializer::initialize(const Rcpp::List &grid_input) {
  GridInitResult res;

  // Read Phreeqc script
  if (grid_input.containsElementNamed("pqc_in_file")) {
    res.pqc_script = readFileContents(Rcpp::as<std::string>(grid_input["pqc_in_file"]));
  } else if (grid_input.containsElementNamed("pqc_in_string")) {
    res.pqc_script = Rcpp::as<std::string>(grid_input["pqc_in_string"]);
  } else {
    throw std::runtime_error("GridInitializer: Neither 'pqc_in_file' nor 'pqc_in_string' provided.");
  }

  // Read Phreeqc database
  if (grid_input.containsElementNamed("pqc_db_file")) {
    res.database = readFileContents(Rcpp::as<std::string>(grid_input["pqc_db_file"]));
  } else if (grid_input.containsElementNamed("pqc_db_string")) {
    res.database = Rcpp::as<std::string>(grid_input["pqc_db_string"]);
  } else {
    throw std::runtime_error("GridInitializer: Neither 'pqc_db_file' nor 'pqc_db_string' provided.");
  }

  if (!grid_input.containsElementNamed("grid_def")) {
    throw std::runtime_error("GridInitializer: 'grid_def' element missing from grid setup.");
  }
  Rcpp::IntegerMatrix grid_def = grid_input["grid_def"];

  if (!grid_input.containsElementNamed("grid_size")) {
    throw std::runtime_error("GridInitializer: 'grid_size' element missing from grid setup.");
  }
  Rcpp::NumericVector grid_size = grid_input["grid_size"];

  res.n_rows = static_cast<std::uint32_t>(grid_def.nrow());
  res.n_cols = static_cast<std::uint32_t>(grid_def.ncol());

  res.s_x = grid_size[0];
  res.s_y = grid_size[1];

  res.dim = (res.n_cols == 1) ? 1 : 2;

  if (res.n_cols > 1 && res.n_rows == 1) {
    throw std::runtime_error(
        "Dimensions of grid definition does not match expected format (n_rows > 1, n_cols >= 1).");
  }

  if (res.dim != grid_size.size()) {
    throw std::runtime_error(
        "Dimensions of grid does not match the dimension of grid definition.");
  }

  if (res.s_y <= 0.0 || res.s_x <= 0.0) {
    throw std::runtime_error("Grid size must be positive.");
  }

  res.with_redox = grid_input.containsElementNamed("pqc_with_redox")
                       ? Rcpp::as<bool>(grid_input["pqc_with_redox"])
                       : false;

  // Support both "pqc_with_h0_o0" and legacy typo "pqc_wth_h0_o0"
  if (grid_input.containsElementNamed("pqc_with_h0_o0")) {
    res.with_h0_o0 = Rcpp::as<bool>(grid_input["pqc_with_h0_o0"]);
  } else if (grid_input.containsElementNamed("pqc_wth_h0_o0")) {
    res.with_h0_o0 = Rcpp::as<bool>(grid_input["pqc_wth_h0_o0"]);
  } else {
    res.with_h0_o0 = false;
  }

  if (res.with_h0_o0 && !res.with_redox) {
    throw std::runtime_error("Output of H(0) and O(0) can only be used with redox.");
  }

  if (grid_input.containsElementNamed("constant_cells") &&
      !Rf_isNull(grid_input["constant_cells"])) {
    res.constant_cells =
        Rcpp::as<std::vector<std::uint32_t>>(grid_input["constant_cells"]);
  }

  if (grid_input.containsElementNamed("porosity") &&
      !Rf_isNull(grid_input["porosity"])) {
    res.porosity = Rcpp::as<std::vector<double>>(grid_input["porosity"]);
  }

  res.pqc_mat = PhreeqcMatrix(res.database, res.pqc_script, res.with_h0_o0, res.with_redox);
  res.transport_names = res.pqc_mat.getMatrixTransported();

  // Deduplicate and sort IDs natively
  std::set<int> unique_set(grid_def.begin(), grid_def.end());
  res.pqc_ids.assign(unique_set.begin(), unique_set.end());

  res.initial_grid = expandGridNative(res.pqc_mat, res.pqc_ids, grid_def, res.n_rows, res.n_cols);

  return res;
}

} // namespace poet
