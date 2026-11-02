#ifndef POET_INIT_GRID_INITIALIZER_HPP_
#define POET_INIT_GRID_INITIALIZER_HPP_

#include "DataStructures/Field.hpp"
#include "PhreeqcMatrix.hpp"

#include <Rcpp.h>
#include <cstdint>
#include <string>
#include <vector>

namespace poet {

/**
 * @brief Parameters resulting from grid initialization.
 */
struct GridInitResult {
  std::uint8_t dim{0};
  std::uint32_t n_cols{0};
  std::uint32_t n_rows{0};
  double s_x{0.0};
  double s_y{0.0};
  std::vector<std::uint32_t> constant_cells;
  std::vector<double> porosity;
  Field initial_grid;
  std::string database;
  std::string pqc_script;
  bool with_h0_o0{false};
  bool with_redox{false};
  std::vector<int> pqc_ids;
  std::vector<std::string> transport_names;
  PhreeqcMatrix pqc_mat;
};

/**
 * @brief Parses grid configuration and builds initial domain field natively.
 */
class GridInitializer {
public:
  /**
   * @brief Initialize grid setup from R input list.
   *
   * @param grid_input R list containing grid definitions
   * @return GridInitResult Fully populated grid initialization result
   */
  static GridInitResult initialize(const Rcpp::List &grid_input);

  /**
   * @brief Natively expands PhreeqcMatrix rows into a poet::Field without R runtime roundtrips.
   *
   * @param pqc_mat PhreeqcMatrix containing geochemical solution data
   * @param unique_ids Sorted unique cell IDs from the grid definition
   * @param grid_def Matrix defining cell IDs across the spatial grid
   * @param n_rows Grid rows count
   * @param n_cols Grid columns count
   * @return Field Populated domain Field
   */
  static Field expandGridNative(const PhreeqcMatrix &pqc_mat,
                                const std::vector<int> &unique_ids,
                                const Rcpp::IntegerMatrix &grid_def,
                                std::uint32_t n_rows, std::uint32_t n_cols);
};

} // namespace poet

#endif // POET_INIT_GRID_INITIALIZER_HPP_

