#include "InitialList.hpp"
#include "DataStructures/NamedVector.hpp"
#include "PhreeqcMatrix.hpp"
#include <Rcpp/internal/wrap.h>
#include <Rcpp/iostream/Rstreambuf.h>
#include <Rcpp/proxy/ProtectedProxy.h>
#include <Rcpp/vector/instantiation.h>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <vector>

namespace poet {
void InitialList::initializeFromList(const Rcpp::List &setup) {
  PhreeqcMatrix phreeqc = prepareGrid(setup[grid_key]);
  initDiffusion(setup[diffusion_key], phreeqc);
  initChemistry(setup[chemistry_key]);
}

// element of the init file by name; init files are read by name, so a
// missing element means a file not written by this poet_init
static SEXP initElement(const Rcpp::List &setup, const char *name) {
  if (!setup.containsElementNamed(name)) {
    throw std::runtime_error(std::string("Init file has no element '") +
                             name + "': re-run poet_init");
  }
  return setup[name];
}

void InitialList::importList(const Rcpp::List &setup, bool minimal) {
  using EN = ExportName;

  this->dim = Rcpp::as<uint8_t>(initElement(setup, EN::GRID_DIM));

  Rcpp::NumericVector grid_specs = initElement(setup, EN::GRID_SPECS);
  this->n_rows = static_cast<std::uint32_t>(grid_specs["n_rows"]);
  this->n_cols = static_cast<std::uint32_t>(grid_specs["n_cols"]);

  Rcpp::NumericVector spatial = initElement(setup, EN::GRID_SPATIAL);
  this->s_y = spatial["s_y"];
  this->s_x = spatial["s_x"];

  this->constant_cells = Rcpp::as<std::vector<uint32_t>>(
      initElement(setup, EN::GRID_CONSTANT));

  this->porosity =
      Rcpp::as<std::vector<double>>(initElement(setup, EN::GRID_POROSITY));

  if (!minimal) {
    this->initial_grid = Rcpp::List(initElement(setup, EN::GRID_INITIAL));
  }

  this->transport_names = Rcpp::as<std::vector<std::string>>(
      initElement(setup, EN::DIFFU_TRANSPORT));
  if (!minimal) {
    this->boundaries = Rcpp::List(initElement(setup, EN::DIFFU_BOUNDARIES));
    this->inner_boundaries =
        Rcpp::List(initElement(setup, EN::DIFFU_INNER_BOUNDARIES));
    this->alpha_x = Rcpp::List(initElement(setup, EN::DIFFU_ALPHA_X));
    this->alpha_y = Rcpp::List(initElement(setup, EN::DIFFU_ALPHA_Y));
  }

  this->database =
      Rcpp::as<std::string>(initElement(setup, EN::CHEM_DATABASE));
  this->pqc_script =
      Rcpp::as<std::string>(initElement(setup, EN::CHEM_PQC_SCRIPT));
  this->with_h0_o0 = Rcpp::as<bool>(initElement(setup, EN::CHEM_WITH_H0_O0));
  this->with_redox = Rcpp::as<bool>(initElement(setup, EN::CHEM_WITH_REDOX));
  this->field_header = Rcpp::as<std::vector<std::string>>(
      initElement(setup, EN::CHEM_FIELD_HEADER));
  this->pqc_ids =
      Rcpp::as<std::vector<int>>(initElement(setup, EN::CHEM_PQC_IDS));

  this->dht_species =
      NamedVector<uint32_t>(initElement(setup, EN::CHEM_DHT_SPECIES));

  this->interp_species = Rcpp::as<NamedVector<uint32_t>>(
      initElement(setup, EN::CHEM_INTERP_SPECIES));

  this->chem_hooks = Rcpp::as<Rcpp::List>(initElement(setup, EN::CHEM_HOOKS));

  this->ai_surrogate_input_script = Rcpp::as<std::string>(
      initElement(setup, EN::AI_SURROGATE_INPUT_SCRIPT));

  // missing in init files written before these options existed: no
  // excluded IDs, pH and pe
  if (setup.containsElementNamed(EN::CHEM_SURROGATE_EXCLUDE_IDS)) {
    this->surrogate_exclude_ids = Rcpp::as<std::vector<int>>(
        setup[EN::CHEM_SURROGATE_EXCLUDE_IDS]);
  }

  if (setup.containsElementNamed(EN::CHEM_PQC_OPTIONAL_ESSENTIALS)) {
    this->optional_essentials = static_cast<OptionalEssentials>(
        Rcpp::as<int>(setup[EN::CHEM_PQC_OPTIONAL_ESSENTIALS]));
  }
}

Rcpp::List InitialList::exportList() {
  using EN = ExportName;

  Rcpp::NumericVector grid_specs(2);
  grid_specs[0] = this->n_rows;
  grid_specs[1] = this->n_cols;
  grid_specs.names() = Rcpp::CharacterVector::create("n_rows", "n_cols");

  Rcpp::NumericVector grid_spatial(2);
  grid_spatial[0] = this->s_y;
  grid_spatial[1] = this->s_x;
  grid_spatial.names() = Rcpp::CharacterVector::create("s_y", "s_x");

  // older Rcpp versions provide List::create only up to 20 arguments: the
  // remaining entries are appended below
  Rcpp::List out = Rcpp::List::create(
    Rcpp::Named(EN::GRID_DIM)                     = this->dim,
    Rcpp::Named(EN::GRID_SPECS)                   = grid_specs,
    Rcpp::Named(EN::GRID_SPATIAL)                 = grid_spatial,
    Rcpp::Named(EN::GRID_CONSTANT)                = Rcpp::wrap(this->constant_cells),
    Rcpp::Named(EN::GRID_POROSITY)                = Rcpp::wrap(this->porosity),
    Rcpp::Named(EN::GRID_INITIAL)                 = this->initial_grid,
    Rcpp::Named(EN::DIFFU_TRANSPORT)              = Rcpp::wrap(this->transport_names),
    Rcpp::Named(EN::DIFFU_BOUNDARIES)             = this->boundaries,
    Rcpp::Named(EN::DIFFU_INNER_BOUNDARIES)       = this->inner_boundaries,
    Rcpp::Named(EN::DIFFU_ALPHA_X)                = this->alpha_x,
    Rcpp::Named(EN::DIFFU_ALPHA_Y)                = this->alpha_y,
    Rcpp::Named(EN::CHEM_DATABASE)                = Rcpp::wrap(this->database),
    Rcpp::Named(EN::CHEM_PQC_SCRIPT)              = Rcpp::wrap(this->pqc_script),
    Rcpp::Named(EN::CHEM_WITH_H0_O0)              = Rcpp::wrap(this->with_h0_o0),
    Rcpp::Named(EN::CHEM_WITH_REDOX)              = Rcpp::wrap(this->with_redox),
    Rcpp::Named(EN::CHEM_PQC_IDS)                 = Rcpp::wrap(this->pqc_ids),
    Rcpp::Named(EN::CHEM_FIELD_HEADER)            = Rcpp::wrap(this->field_header),
    Rcpp::Named(EN::CHEM_DHT_SPECIES)             = this->dht_species,
    Rcpp::Named(EN::CHEM_INTERP_SPECIES)          = Rcpp::wrap(this->interp_species),
    Rcpp::Named(EN::CHEM_HOOKS)                   = this->chem_hooks
  );

  out.push_back(Rcpp::wrap(this->ai_surrogate_input_script),
                EN::AI_SURROGATE_INPUT_SCRIPT);
  out.push_back(Rcpp::wrap(this->surrogate_exclude_ids),
                EN::CHEM_SURROGATE_EXCLUDE_IDS);
  out.push_back(Rcpp::wrap(static_cast<int>(this->optional_essentials)),
                EN::CHEM_PQC_OPTIONAL_ESSENTIALS);

  return out;
}
} // namespace poet