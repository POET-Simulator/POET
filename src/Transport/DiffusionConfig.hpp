#ifndef POET_TRANSPORT_DIFFUSION_CONFIG_HPP_
#define POET_TRANSPORT_DIFFUSION_CONFIG_HPP_

#include "DataStructures/Field.hpp"
#include <tug/Boundary.hpp>

#include <cstdint>
#include <map>
#include <string>
#include <utility>
#include <vector>

namespace poet {

using TugType = double;

/**
 * @brief Configuration and boundary parameters for the diffusion transport module.
 */
struct DiffusionInit {
  using BoundaryMap =
      std::map<std::string, std::vector<tug::BoundaryElement<TugType>>>;

  using InnerBoundaryMap =
      std::map<std::string,
               std::map<std::pair<std::uint32_t, std::uint32_t>, TugType>>;

  std::uint8_t dim{0};
  std::uint32_t n_cols{0};
  std::uint32_t n_rows{0};

  double s_x{0.0};
  double s_y{0.0};

  std::vector<std::uint32_t> constant_cells;
  std::vector<std::string> transport_names;

  BoundaryMap boundaries;
  InnerBoundaryMap inner_boundaries;

  Field alpha_x;
  Field alpha_y;
};

} // namespace poet

#endif // POET_TRANSPORT_DIFFUSION_CONFIG_HPP_

