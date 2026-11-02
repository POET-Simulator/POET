#ifndef POET_CHEMISTRY_CHEMISTRY_CONFIG_HPP_
#define POET_CHEMISTRY_CHEMISTRY_CONFIG_HPP_

#include "Base/RInsidePOET.hpp"
#include "DataStructures/NamedVector.hpp"

#include <cstdint>
#include <string>
#include <vector>

namespace poet {

/**
 * @brief Hook functions called during surrogate/chemistry operations.
 */
struct ChemistryHookFunctions {
  poet::DEFunc dht_fill;
  poet::DEFunc dht_fuzz;
  poet::DEFunc interp_pre;
  poet::DEFunc interp_post;
};

/**
 * @brief Initialization parameters for the reactive chemistry module.
 */
struct ChemistryInit {
  std::uint32_t total_grid_cells{0};

  std::string database;
  std::string pqc_script;
  bool with_h0_o0{false};
  bool with_redox{false};
  std::vector<int> pqc_ids;

  NamedVector<std::uint32_t> dht_species;
  NamedVector<std::uint32_t> interp_species;
  ChemistryHookFunctions hooks;

  std::string ai_surrogate_input_script;
};

} // namespace poet

#endif // POET_CHEMISTRY_CHEMISTRY_CONFIG_HPP_

