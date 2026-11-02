#include "DiffusionInitializer.hpp"

#include <stdexcept>

namespace poet {

std::vector<TugType> DiffusionInitializer::colMajToRowMaj(
    const Rcpp::NumericVector &vec, std::uint32_t n_cols, std::uint32_t n_rows) {
  if (vec.size() == 1) {
    return std::vector<TugType>(n_cols * n_rows, vec[0]);
  }

  if (static_cast<std::size_t>(vec.size()) != static_cast<std::size_t>(n_cols) * n_rows) {
    throw std::runtime_error("DiffusionInitializer: Alpha matrix does not match grid dimensions");
  }

  std::vector<TugType> alpha(n_cols * n_rows);
  for (std::uint32_t i = 0; i < n_cols; i++) {
    for (std::uint32_t j = 0; j < n_rows; j++) {
      alpha[i * n_rows + j] = vec[j * n_cols + i];
    }
  }
  return alpha;
}

static Rcpp::List parseAlphasToRcpp(const SEXP &input,
                                    const std::vector<std::string> &transport_names,
                                    std::uint32_t n_cols,
                                    std::uint32_t n_rows) {
  Rcpp::List out_list;

  Rcpp::Function is_list_func("is.list");
  bool is_list = Rcpp::as<bool>(is_list_func(input));

  if (is_list) {
    const Rcpp::List input_list(input);
    if (input_list.size() != transport_names.size()) {
      throw std::runtime_error(
          "DiffusionInitializer: Length of alphas list does not match number of transport names");
    }

    for (const auto &name : transport_names) {
      if (!input_list.containsElementNamed(name.c_str())) {
        throw std::runtime_error("DiffusionInitializer: Alphas list does not contain transport name: " + name);
      }
      const Rcpp::NumericVector &alpha_col_order_vec = input_list[name];
      out_list[name] = Rcpp::wrap(DiffusionInitializer::colMajToRowMaj(alpha_col_order_vec, n_cols, n_rows));
    }
  } else {
    const Rcpp::NumericVector alpha(input);
    for (const auto &name : transport_names) {
      out_list[name] = Rcpp::wrap(DiffusionInitializer::colMajToRowMaj(alpha, n_cols, n_rows));
    }
  }

  return out_list;
}

DiffusionInit::BoundaryMap DiffusionInitializer::boundaryMapFromRcpp(
    const std::vector<std::string> &trans_names,
    const Rcpp::List &bound_list,
    std::uint32_t n_cols,
    std::uint32_t n_rows) {
  DiffusionInit::BoundaryMap map;

  for (const auto &name : trans_names) {
    if (!bound_list.containsElementNamed(name.c_str())) {
      continue;
    }
    const Rcpp::List &conc_list = bound_list[name];
    tug::Boundary<TugType> bc(n_rows, n_cols);

    for (const auto &side : SIDE_MAPPINGS) {
      if (!conc_list.containsElementNamed(side.side_name)) {
        continue;
      }
      const Rcpp::List &side_list = conc_list[side.side_name];
      const Rcpp::NumericVector &type = side_list["type"];
      const Rcpp::NumericVector &value = side_list["value"];

      if (type.size() != value.size()) {
        throw std::runtime_error("DiffusionInitializer: Boundary type and value are not the same length");
      }

      for (std::size_t i = 0; i < static_cast<std::size_t>(type.size()); i++) {
        if (static_cast<tug::BC_TYPE>(type[i]) == tug::BC_TYPE_CONSTANT) {
          bc.setBoundaryElementConstant(static_cast<tug::BC_SIDE>(side.tug_side), i, value[i]);
        }
      }
    }

    map[name] = bc.serialize();
  }

  return map;
}

DiffusionInit::InnerBoundaryMap DiffusionInitializer::innerBoundaryMapFromRcpp(
    const std::vector<std::string> &trans_names,
    const Rcpp::List &inner_bound_list) {
  DiffusionInit::InnerBoundaryMap map;

  if (inner_bound_list.size() == 0) {
    return map;
  }

  for (const auto &name : trans_names) {
    if (!inner_bound_list.containsElementNamed(name.c_str())) {
      continue;
    }
    const Rcpp::List &conc_list = inner_bound_list[name];
    std::map<std::pair<std::uint32_t, std::uint32_t>, TugType> inner_bc;

    const Rcpp::NumericVector &row = conc_list["row"];
    const Rcpp::NumericVector &col = conc_list["col"];
    const Rcpp::NumericVector &value = conc_list["value"];

    if (row.size() != col.size() || row.size() != value.size()) {
      throw std::runtime_error("DiffusionInitializer: Inner boundary vectors are not the same length");
    }

    for (std::size_t i = 0; i < static_cast<std::size_t>(row.size()); i++) {
      inner_bc[std::make_pair(static_cast<std::uint32_t>(row[i]),
                              static_cast<std::uint32_t>(col[i]))] = value[i];
    }

    map[name] = inner_bc;
  }

  return map;
}

DiffusionInitResult DiffusionInitializer::initialize(
    const Rcpp::List &diffusion_input,
    const PhreeqcMatrix &phreeqc,
    const std::vector<std::string> &transport_names,
    std::uint32_t n_cols,
    std::uint32_t n_rows,
    std::uint8_t dim,
    double s_x,
    double s_y,
    const std::vector<std::uint32_t> &constant_cells) {
  DiffusionInitResult res;

  res.params.dim = dim;
  res.params.n_cols = n_cols;
  res.params.n_rows = n_rows;
  res.params.s_x = s_x;
  res.params.s_y = s_y;
  res.params.constant_cells = constant_cells;
  res.params.transport_names = transport_names;

  Rcpp::List boundaries_input;
  if (diffusion_input.containsElementNamed("boundaries") &&
      !Rf_isNull(diffusion_input["boundaries"])) {
    boundaries_input = diffusion_input["boundaries"];
  }

  Rcpp::List inner_boundaries_input;
  if (diffusion_input.containsElementNamed("inner_boundaries") &&
      !Rf_isNull(diffusion_input["inner_boundaries"])) {
    inner_boundaries_input = diffusion_input["inner_boundaries"];
  }

  // Resolve boundaries for each transported species
  Rcpp::List bound_list;
  Rcpp::List inner_bound_list;

  for (const auto &species_name : transport_names) {
    Rcpp::List spec_list;

    for (const auto &side : SIDE_MAPPINGS) {
      const bool is_vertical = (side.tug_side == tug::BC_SIDE_RIGHT || side.tug_side == tug::BC_SIDE_LEFT);
      const std::size_t count = is_vertical ? n_rows : n_cols;

      Rcpp::NumericVector c_type(count, static_cast<double>(tug::BC_TYPE_CLOSED));
      Rcpp::NumericVector c_value(count, 0.0);

      if (boundaries_input.containsElementNamed(side.side_name)) {
        const Rcpp::List mapping = boundaries_input[side.side_name];
        const Rcpp::IntegerVector cells = mapping["cell"];
        const Rcpp::IntegerVector values = mapping["sol_id"];
        const Rcpp::CharacterVector type_str = mapping["type"];

        if (cells.size() != values.size()) {
          throw std::runtime_error(
              "DiffusionInitializer: Boundary [" + std::string(side.side_name) +
              "] cells and values are not the same length");
        }

        for (int i = 0; i < cells.size(); i++) {
          const auto c_id = cells[i] - 1;
          if (c_id < 0 || static_cast<std::size_t>(c_id) >= count) {
            throw std::runtime_error("DiffusionInitializer: Boundary cell index out of range: " + std::to_string(cells[i]));
          }

          if (type_str[i] == "closed") {
            c_type[c_id] = static_cast<double>(tug::BC_TYPE_CLOSED);
          } else if (type_str[i] == "constant") {
            c_type[c_id] = static_cast<double>(tug::BC_TYPE_CONSTANT);
            c_value[c_id] = static_cast<TugType>(phreeqc(values[i], species_name));
          } else {
            throw std::runtime_error("DiffusionInitializer: Unknown boundary type: " + std::string(type_str[i]));
          }
        }
      }

      spec_list[side.side_name] = Rcpp::List::create(
          Rcpp::Named("type") = c_type, Rcpp::Named("value") = c_value);
    }

    bound_list[species_name] = spec_list;

    if (inner_boundaries_input.size() > 0) {
      const Rcpp::NumericVector &inner_row_vec = inner_boundaries_input["row"];
      const Rcpp::NumericVector &inner_col_vec = inner_boundaries_input["col"];
      const Rcpp::NumericVector &inner_pqc_id_vec = inner_boundaries_input["sol_id"];

      if (inner_row_vec.size() != inner_col_vec.size() ||
          inner_row_vec.size() != inner_pqc_id_vec.size()) {
        throw std::runtime_error("DiffusionInitializer: Inner boundary vectors are not the same length");
      }

      std::vector<std::uint32_t> rows;
      std::vector<std::uint32_t> cols;
      std::vector<TugType> c_value;

      for (std::size_t i = 0; i < static_cast<std::size_t>(inner_row_vec.size()); i++) {
        rows.push_back(static_cast<std::uint32_t>(inner_row_vec[i] - 1));
        cols.push_back(static_cast<std::uint32_t>(inner_col_vec[i] - 1));
        c_value.push_back(static_cast<TugType>(phreeqc(inner_pqc_id_vec[i], species_name)));
      }

      inner_bound_list[species_name] =
          Rcpp::List::create(Rcpp::Named("row") = Rcpp::wrap(rows),
                             Rcpp::Named("col") = Rcpp::wrap(cols),
                             Rcpp::Named("value") = Rcpp::wrap(c_value));
    }
  }

  res.boundaries_rcpp = bound_list;
  res.inner_boundaries_rcpp = inner_bound_list;

  const SEXP &alpha_x_in = diffusion_input["alpha_x"];
  const SEXP &alpha_y_in = diffusion_input["alpha_y"];

  res.alpha_x_rcpp = parseAlphasToRcpp(alpha_x_in, transport_names, n_cols, n_rows);
  res.alpha_y_rcpp = parseAlphasToRcpp(alpha_y_in, transport_names, n_cols, n_rows);

  res.params.boundaries = boundaryMapFromRcpp(transport_names, res.boundaries_rcpp, n_cols, n_rows);
  res.params.inner_boundaries = innerBoundaryMapFromRcpp(transport_names, res.inner_boundaries_rcpp);
  res.params.alpha_x = Field(res.alpha_x_rcpp);
  res.params.alpha_y = Field(res.alpha_y_rcpp);

  return res;
}

} // namespace poet
