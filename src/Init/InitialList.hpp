#pragma once

#include "Base/RInsidePOET.hpp"
#include "Base/PhreeqcMatrixUtils.hpp"
#include "DataStructures/NamedVector.hpp"
#include "PhreeqcMatrix.hpp"
#include <Rcpp/vector/instantiation.h>
#include <set>
#include <tug/Boundary.hpp>

#include <RInside.h>
#include <Rcpp.h>
#include <array>
#include <cstddef>
#include <cstdint>

#include <map>
#include <string>
#include <utility>
#include <vector>

#include <DataStructures/Field.hpp>

namespace poet {

using TugType = double;

class InitialList {
public:
  InitialList(RInside &R) : R(R){};

  void initializeFromList(const Rcpp::List &setup);

  // print the PhreeqcMatrix while initializing (poet_init --pqc-debug)
  void setPqcDebug(bool debug) { this->pqc_debug = debug; }

  void importList(const Rcpp::List &setup, bool minimal = false);
  Rcpp::List exportList();

  Field getInitialGrid() const { return Field(this->initial_grid); }

private:
  RInside &R;

  // names of the elements of the init file: written by exportList and read
  // back by importList by name, so their order does not matter
  struct ExportName {
    static constexpr const char *GRID_DIM                     = "grid_dim";
    static constexpr const char *GRID_SPECS                   = "grid_specs";
    static constexpr const char *GRID_SPATIAL                 = "grid_spatial";
    static constexpr const char *GRID_CONSTANT                = "grid_constant";
    static constexpr const char *GRID_POROSITY                = "grid_porosity";
    static constexpr const char *GRID_INITIAL                 = "grid_initial";
    static constexpr const char *DIFFU_TRANSPORT              = "diffu_transport";
    static constexpr const char *DIFFU_BOUNDARIES             = "diffu_boundaries";
    static constexpr const char *DIFFU_INNER_BOUNDARIES       = "diffu_inner_boundaries";
    static constexpr const char *DIFFU_ALPHA_X                = "diffu_alpha_x";
    static constexpr const char *DIFFU_ALPHA_Y                = "diffu_alpha_y";
    static constexpr const char *CHEM_DATABASE                = "chem_database";
    static constexpr const char *CHEM_PQC_SCRIPT              = "chem_pqc_script";
    static constexpr const char *CHEM_WITH_H0_O0              = "chem_with_h0_o0";
    static constexpr const char *CHEM_WITH_REDOX              = "chem_with_redox";
    static constexpr const char *CHEM_PQC_IDS                 = "chem_pqc_ids";
    static constexpr const char *CHEM_FIELD_HEADER            = "chem_field_header";
    static constexpr const char *CHEM_DHT_SPECIES             = "chem_dht_species";
    static constexpr const char *CHEM_INTERP_SPECIES          = "chem_interp_species";
    static constexpr const char *CHEM_HOOKS                   = "chem_hooks";
    static constexpr const char *AI_SURROGATE_INPUT_SCRIPT    = "ai_surrogate_input_script";
    static constexpr const char *CHEM_SURROGATE_EXCLUDE_IDS   = "chem_surrogate_exclude_ids";
    static constexpr const char *CHEM_PQC_OPTIONAL_ESSENTIALS = "chem_pqc_optional_essentials";
  };

  // Grid members
  static constexpr const char *grid_key = "Grid";

  enum class GridMembers {
    PQC_SCRIPT_STRING,
    PQC_SCRIPT_FILE,
    PQC_WITH_REDOX,
    PQC_WITH_H0_O0,
    PQC_DB_STRING,
    PQC_DB_FILE,
    GRID_DEF,
    GRID_SIZE,
    CONSTANT_CELLS,
    POROSITY,
    PQC_OPTIONAL_ESSENTIALS,
    ENUM_SIZE
  };

  static constexpr std::size_t size_GridMembers =
      static_cast<std::size_t>(InitialList::GridMembers::ENUM_SIZE);

  static constexpr std::array<const char *, size_GridMembers>
      GridMembersString = {"pqc_in_string", "pqc_in_file",   "pqc_with_redox",
                           "pqc_with_h0_o0", "pqc_db_string", "pqc_db_file",
                           "grid_def",      "grid_size",     "constant_cells",
                           "porosity",      "pqc_optional_essentials"};

  constexpr const char *GRID_MEMBER_STR(GridMembers member) const {
    return GridMembersString[static_cast<std::size_t>(member)];
  }

  // std::unique_ptr<PhreeqcMatrix> pqc_mat;

  PhreeqcMatrix prepareGrid(const Rcpp::List &grid_input);

  bool pqc_debug{false};

  std::uint8_t dim{0};

  std::uint32_t n_cols{0};
  std::uint32_t n_rows{0};

  double s_x{0};
  double s_y{0};

  std::vector<std::uint32_t> constant_cells;
  std::vector<double> porosity;

  Rcpp::List initial_grid;

public:
  struct DiffusionInit {
    using BoundaryMap =
        std::map<std::string, std::vector<tug::BoundaryElement<TugType>>>;

    using InnerBoundaryMap =
        std::map<std::string,
                 std::map<std::pair<std::uint32_t, std::uint32_t>, TugType>>;

    uint8_t dim;
    std::uint32_t n_cols;
    std::uint32_t n_rows;

    double s_x;
    double s_y;

    std::vector<std::uint32_t> constant_cells;

    std::vector<std::string> transport_names;

    BoundaryMap boundaries;
    InnerBoundaryMap inner_boundaries;

    Field alpha_x;
    Field alpha_y;
  };

  DiffusionInit getDiffusionInit() const;

private:
  // Diffusion members
  static constexpr const char *diffusion_key = "Diffusion";

  enum class DiffusionMembers {
    BOUNDARIES,
    INNER_BOUNDARIES,
    ALPHA_X,
    ALPHA_Y,
    ENUM_SIZE
  };

  static constexpr std::size_t size_DiffusionMembers =
      static_cast<std::size_t>(InitialList::DiffusionMembers::ENUM_SIZE);

  static constexpr std::array<const char *, size_DiffusionMembers>
      DiffusionMembersString = {"boundaries", "inner_boundaries", "alpha_x",
                                "alpha_y"};

  constexpr const char *DIFFU_MEMBER_STR(DiffusionMembers member) const {
    return DiffusionMembersString[static_cast<std::size_t>(member)];
  }

  void initDiffusion(const Rcpp::List &diffusion_input,
                     const PhreeqcMatrix &phreeqc);
  std::pair<Rcpp::List, Rcpp::List>
  resolveBoundaries(const Rcpp::List &boundaries_list,
                    const Rcpp::List &inner_boundaries,
                    const PhreeqcMatrix &phreeqc_mat);

  Rcpp::List boundaries;
  Rcpp::List inner_boundaries;

  Rcpp::List alpha_x;
  Rcpp::List alpha_y;

  std::vector<std::string> transport_names;

  // Chemistry Members
  static constexpr const char *chemistry_key = "Chemistry";

  void initChemistry(const Rcpp::List &chem_input);

  std::vector<std::string> field_header;

  std::string database;
  std::string pqc_script;
  bool with_h0_o0{false};
  bool with_redox{false};
  OptionalEssentials optional_essentials{OPTIONAL_ESSENTIALS_DEFAULT};
  // std::vector<std::string> pqc_scripts;
  std::vector<int> pqc_ids;

  NamedVector<std::uint32_t> dht_species;

  NamedVector<std::uint32_t> interp_species;

  // Cell IDs excluded from DHT and interpolation
  std::vector<int> surrogate_exclude_ids;

  // Path to R script that the user defines in the input file
  std::string ai_surrogate_input_script;

  Rcpp::List chem_hooks;

  const std::set<std::string> hook_name_list{"dht_fill", "dht_fuzz",
                                             "interp_pre", "interp_reconstruct",
                                             "interp_post"};

public:
  struct ChemistryHookFunctions {
    poet::DEFunc dht_fill;
    poet::DEFunc dht_fuzz;
    poet::DEFunc interp_pre;
    // (input, result) -> full output vector replacing the interpolated one
    poet::DEFunc interp_reconstruct;
    poet::DEFunc interp_post;
  };

  struct ChemistryInit {
    uint32_t total_grid_cells;

    // std::vector<std::string> field_header;

    std::string database;
    std::string pqc_script;
    bool with_h0_o0;
    bool with_redox;
    OptionalEssentials optional_essentials;
    std::vector<int> pqc_ids;

    // print the PhreeqcMatrix on the workers (poet --pqc-debug)
    bool pqc_debug{false};

    // std::map<int, std::string> pqc_input;

    // std::vector<std::string> pqc_sol_order;

    NamedVector<std::uint32_t> dht_species;
    NamedVector<std::uint32_t> interp_species;
    std::vector<int> surrogate_exclude_ids;
    ChemistryHookFunctions hooks;

    std::string ai_surrogate_input_script;
  };

  ChemistryInit getChemistryInit() const;
};
} // namespace poet