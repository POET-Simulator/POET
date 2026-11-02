#ifndef POET_INIT_DIFFUSION_INITIALIZER_HPP_
#define POET_INIT_DIFFUSION_INITIALIZER_HPP_

#include "PhreeqcMatrix.hpp"
#include "Transport/DiffusionConfig.hpp"

#include <Rcpp.h>
#include <array>
#include <cstdint>
#include <string>
#include <utility>
#include <vector>

namespace poet {

/**
 * @brief Parameters and serialized forms produced during diffusion initialization.
 */
struct DiffusionInitResult {
  DiffusionInit params;

  // Serialized Rcpp representations required for backwards-compatible .qs2 export
  Rcpp::List boundaries_rcpp;
  Rcpp::List inner_boundaries_rcpp;
  Rcpp::List alpha_x_rcpp;
  Rcpp::List alpha_y_rcpp;
};

/**
 * @brief Handles diffusion boundary conditions and alpha matrix processing.
 */
class DiffusionInitializer {
public:
  struct TugSideMapping {
    std::uint8_t tug_side;
    const char *side_name;
  };

  static constexpr std::array<TugSideMapping, 4> SIDE_MAPPINGS{{
      {tug::BC_SIDE_RIGHT, "E"},
      {tug::BC_SIDE_LEFT, "W"},
      {tug::BC_SIDE_TOP, "N"},
      {tug::BC_SIDE_BOTTOM, "S"},
  }};

  /**
   * @brief Initialize diffusion setup from user script R input and PhreeqcMatrix.
   */
  static DiffusionInitResult initialize(const Rcpp::List &diffusion_input,
                                       const PhreeqcMatrix &phreeqc,
                                       const std::vector<std::string> &transport_names,
                                       std::uint32_t n_cols,
                                       std::uint32_t n_rows,
                                       std::uint8_t dim,
                                       double s_x,
                                       double s_y,
                                       const std::vector<std::uint32_t> &constant_cells);

  /**
   * @brief Deserializes boundary elements from Rcpp::List into a tug BoundaryMap.
   */
  static DiffusionInit::BoundaryMap
  boundaryMapFromRcpp(const std::vector<std::string> &transport_names,
                      const Rcpp::List &bound_list,
                      std::uint32_t n_cols,
                      std::uint32_t n_rows);

  /**
   * @brief Deserializes inner boundaries from Rcpp::List into an InnerBoundaryMap.
   */
  static DiffusionInit::InnerBoundaryMap
  innerBoundaryMapFromRcpp(const std::vector<std::string> &transport_names,
                           const Rcpp::List &inner_bound_list);

  /**
   * @brief Transposes column-major alpha vector to row-major format.
   */
  static std::vector<TugType> colMajToRowMaj(const Rcpp::NumericVector &vec,
                                             std::uint32_t n_cols,
                                             std::uint32_t n_rows);
};

} // namespace poet

#endif // POET_INIT_DIFFUSION_INITIALIZER_HPP_

