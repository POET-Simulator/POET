#ifndef POET_INIT_INITIAL_LIST_HPP_
#define POET_INIT_INITIAL_LIST_HPP_

#include "Base/RInsidePOET.hpp"
#include "Chemistry/ChemistryConfig.hpp"
#include "DataStructures/Field.hpp"
#include "DataStructures/NamedVector.hpp"
#include "Init/ChemistryInitializer.hpp"
#include "Init/DiffusionInitializer.hpp"
#include "Init/GridInitializer.hpp"
#include "PhreeqcMatrix.hpp"
#include "Transport/DiffusionConfig.hpp"

#include <RInside.h>
#include <Rcpp.h>
#include <cstdint>
#include <string>
#include <vector>

namespace poet {

/**
 * @brief Facade orchestrator for simulation initialization and serialization.
 *
 * Coordinates GridInitializer, DiffusionInitializer, and ChemistryInitializer.
 * Provides backwards-compatible .qs2 / .rds export and import.
 */
class InitialList {
public:
  using DiffusionInit = poet::DiffusionInit;
  using ChemistryInit = poet::ChemistryInit;
  using ChemistryHookFunctions = poet::ChemistryHookFunctions;

  InitialList() = default;
  explicit InitialList(RInside &) {}

  /**
   * @brief Parse all simulation sub-components from the top-level user setup list.
   *
   * @param setup R list containing 'Grid', 'Diffusion', and 'Chemistry' sublists
   */
  void initializeFromList(const Rcpp::List &setup);

  /**
   * @brief Deserializes a previously exported setup list (e.g. from .qs2/.rds).
   *
   * @param setup Serialized Rcpp::List
   * @param minimal If true, skips master-only grid and diffusion boundary data (worker mode)
   */
  void importList(const Rcpp::List &setup, bool minimal = false);

  /**
   * @brief Deserializes a simulation setup from an HDF5 file.
   */
  void importHDF5(const std::string &filePath, bool minimal = false);

  bool hasTimestepsFromHDF5() const { return !hdf5_timesteps_.empty(); }
  const std::vector<double> &getTimestepsFromHDF5() const { return hdf5_timesteps_; }

  /**
   * @brief Serializes the simulation state into an HDF5 file.
   */
  void exportHDF5(const std::string &filePath);

  /**
   * @brief Serializes the simulation state into an Rcpp::List for storage.
   */
  Rcpp::List exportList();

  Field getInitialGrid() const { return initial_grid_; }
  DiffusionInit getDiffusionInit() const { return diffusion_params_; }
  ChemistryInit getChemistryInit() const { return chemistry_params_; }

private:
  enum class ExportList {
    GRID_DIM,
    GRID_SPECS,
    GRID_SPATIAL,
    GRID_CONSTANT,
    GRID_POROSITY,
    GRID_INITIAL,
    DIFFU_TRANSPORT,
    DIFFU_BOUNDARIES,
    DIFFU_INNER_BOUNDARIES,
    DIFFU_ALPHA_X,
    DIFFU_ALPHA_Y,
    CHEM_DATABASE,
    CHEM_PQC_SCRIPT,
    CHEM_PQC_WITH_H0_O0,
    CHEM_PQC_WITH_REDOX,
    CHEM_PQC_IDS,
    CHEM_FIELD_HEADER,
    CHEM_DHT_SPECIES,
    CHEM_INTERP_SPECIES,
    CHEM_HOOKS,
    AI_SURROGATE_INPUT_SCRIPT,
    ENUM_SIZE
  };

  static constexpr const char *GRID_KEY = "Grid";
  static constexpr const char *DIFFUSION_KEY = "Diffusion";
  static constexpr const char *CHEMISTRY_KEY = "Chemistry";

  // Domain configurations
  DiffusionInit diffusion_params_;
  ChemistryInit chemistry_params_;
  Field initial_grid_;

  // Grid metadata
  std::uint8_t dim_{0};
  std::uint32_t n_cols_{0};
  std::uint32_t n_rows_{0};
  double s_x_{0.0};
  double s_y_{0.0};
  std::vector<std::uint32_t> constant_cells_;
  std::vector<double> porosity_;

  // Diffusion & Chemistry serialized Rcpp lists
  Rcpp::List boundaries_;
  Rcpp::List raw_boundaries_;
  Rcpp::List inner_boundaries_;
  Rcpp::List raw_inner_boundaries_;
  Rcpp::List alpha_x_;
  Rcpp::List alpha_y_;
  Rcpp::List chem_hooks_;

  std::vector<std::string> transport_names_;
  std::vector<std::string> field_header_;
  std::string database_;
  std::string pqc_script_;
  bool with_h0_o0_{false};
  bool with_redox_{false};
  std::vector<int> pqc_ids_;
  NamedVector<std::uint32_t> dht_species_;
  NamedVector<std::uint32_t> interp_species_;
  std::string ai_surrogate_input_script_;

  std::unique_ptr<PhreeqcMatrix> pqc_mat_;
  std::vector<double> hdf5_timesteps_;
};

} // namespace poet

#endif // POET_INIT_INITIAL_LIST_HPP_
