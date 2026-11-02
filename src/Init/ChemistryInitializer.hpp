#ifndef POET_INIT_CHEMISTRY_INITIALIZER_HPP_
#define POET_INIT_CHEMISTRY_INITIALIZER_HPP_

#include "Chemistry/ChemistryConfig.hpp"

#include <Rcpp.h>
#include <cstdint>
#include <string>
#include <vector>

namespace poet {

/**
 * @brief Parameters and serialized forms produced during chemistry initialization.
 */
struct ChemistryInitResult {
  ChemistryInit params;

  // Serialized Rcpp representations required for backwards-compatible .qs2 export
  Rcpp::List chem_hooks_rcpp;
};

/**
 * @brief Handles geochemical surrogate species and simulation hook setup.
 */
class ChemistryInitializer {
public:
  /**
   * @brief Initialize chemistry parameters from user R input list and grid metadata.
   */
  static ChemistryInitResult initialize(const Rcpp::List &chem_input,
                                       std::uint32_t total_cells,
                                       const std::string &database,
                                       const std::string &pqc_script,
                                       bool with_h0_o0,
                                       bool with_redox,
                                       const std::vector<int> &pqc_ids);
};

} // namespace poet

#endif // POET_INIT_CHEMISTRY_INITIALIZER_HPP_

