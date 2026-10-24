#include "Init/InitialList.hpp"
#include "Interpolation.hpp"

#include "DHT_Wrapper.hpp"
#include "DataStructures/NamedVector.hpp"
#include "HashFunctions.hpp"
#include "LookupKey.hpp"
#include "Rounding.hpp"

#include <Rcpp.h>
#include <Rcpp/proxy/ProtectedProxy.h>
#include <Rinternals.h>

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <iterator>
#include <memory>
#include <mpi.h>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

extern "C" {
#include "DHT.h"
}

namespace poet {

InterpolationModule::InterpolationModule(
    std::uint32_t entries_per_bucket, std::uint64_t size_per_process,
    std::uint32_t min_entries_needed, DHT_Wrapper &dht,
    const NamedVector<std::uint32_t> &interp_key_signifs,
    const std::vector<std::int32_t> &dht_key_indices,
    const std::vector<std::string> &_out_names,
    const InitialList::ChemistryHookFunctions &_hooks)
    : dht_instance(dht), key_signifs(interp_key_signifs),
      key_indices(dht_key_indices), min_entries_needed(min_entries_needed),
      dht_names(dht.getKeySpecies().getNames()), out_names(_out_names),
      hooks(_hooks) {

  // the cell ID is an additional key element (see roundKey)
  initPHT(this->key_signifs.size() + (dht.hasHetIDs() ? 1 : 0),
          entries_per_bucket, size_per_process, dht.getCommunicator());

  pht->setSourceDHT(dht.getDHT());
}

void InterpolationModule::initPHT(std::uint32_t key_count,
                                  std::uint32_t entries_per_bucket,
                                  std::uint32_t size_per_process,
                                  MPI_Comm communicator) {
  uint32_t key_size = key_count * sizeof(Lookup_Keyelement) + sizeof(double);
  uint32_t data_size = sizeof(DHT_Location);

  pht = std::make_unique<ProximityHashTable>(
      key_size, data_size, entries_per_bucket, size_per_process, communicator);
}

void InterpolationModule::writePairs() {
  const auto in = this->dht_instance.getDHTResults();
  for (int i = 0; i < in.filledDHT.size(); i++) {
    if (in.filledDHT[i]) {
      const auto coarse_key = roundKey(in.keys[i]);
      pht->writeLocationToPHT(coarse_key, in.locations[i]);
    }
  }
}

void InterpolationModule::tryInterpolation(WorkPackage &work_package) {
  interp_result.status.resize(work_package.size, NOT_NEEDED);

  const auto dht_results = this->dht_instance.getDHTResults();

  for (int wp_i = 0; wp_i < work_package.size; wp_i++) {
    if (dht_instance.isExcluded(work_package.input[wp_i][0])) {
      interp_result.status[wp_i] = INSUFFICIENT_DATA;
      continue;
    }

    if (work_package.mapping[wp_i] != CHEM_PQC) {
      interp_result.status[wp_i] = NOT_NEEDED;
      continue;
    }

    const auto rounded_key = roundKey(dht_results.keys[wp_i]);

    auto pht_result =
        pht->query(rounded_key, this->min_entries_needed,
                   dht_instance.getInputCount(), dht_instance.getOutputCount());

    if (pht_result.size < this->min_entries_needed) {
      interp_result.status[wp_i] = INSUFFICIENT_DATA;
      continue;
    }

    if (hooks.interp_pre.isValid()) {
      NamedVector<double> nv_in(this->out_names, work_package.input[wp_i]);

      std::vector<int> rm_indices = Rcpp::as<std::vector<int>>(
          hooks.interp_pre(nv_in, pht_result.in_values));

      pht_result.size -= rm_indices.size();

      if (pht_result.size < this->min_entries_needed) {
        interp_result.status[wp_i] = INSUFFICIENT_DATA;
        continue;
      }

      for (const auto &index : rm_indices) {
        pht_result.in_values.erase(
            std::next(pht_result.in_values.begin(), index - 1));
        pht_result.out_values.erase(
            std::next(pht_result.out_values.begin(), index - 1));
      }
    }

#ifdef POET_PHT_ADD
    this->pht->incrementReadCounter(roundKey(rounded_key));
#endif

    const int cell_id = static_cast<int>(work_package.input[wp_i][0]);

    if (!to_calc_cache.contains(cell_id)) {
      const std::vector<std::int32_t> &to_calc = dht_instance.getKeyElements();
      ToCalc keep;

      for (std::size_t i = 0; i < to_calc.size(); i++) {
        if (!std::isnan(work_package.input[wp_i][to_calc[i]])) {
          keep.data_indices.push_back(to_calc[i]);
          keep.key_positions.push_back(i);
        }
      }

      to_calc_cache[cell_id] = keep;
    }

    double start_fc = MPI_Wtime();

    const ToCalc &keep = to_calc_cache[cell_id];
    work_package.output[wp_i] =
        f_interpolate(keep.data_indices, keep.key_positions,
                      work_package.input[wp_i], pht_result.in_values,
                      pht_result.out_values);

    if (hooks.interp_reconstruct.isValid()) {
      work_package.output[wp_i] =
          reconstructOutput(work_package.input[wp_i], work_package.output[wp_i]);
    }

    if (hooks.interp_post.isValid()) {
      NamedVector<double> nv_result(this->out_names, work_package.output[wp_i]);
      if (Rcpp::as<bool>(hooks.interp_post(nv_result))) {
        interp_result.status[wp_i] = INSUFFICIENT_DATA;
        continue;
      }
    }

    // interp_result.results[i][0] = mean_water;
    this->interp_t += MPI_Wtime() - start_fc;

    this->interpolations++;

    work_package.mapping[wp_i] = CHEM_INTERP;
    interp_result.status[wp_i] = RES_OK;
  }
}

// The hook returns the full output, either positional (same order as the
// field) or named, in which case it is reordered by name
std::vector<double>
InterpolationModule::reconstructOutput(const std::vector<double> &input,
                                       const std::vector<double> &result) {
  NamedVector<double> nv_in(this->out_names, input);
  NamedVector<double> nv_result(this->out_names, result);

  Rcpp::NumericVector ret(hooks.interp_reconstruct(nv_in, nv_result));

  if (ret.size() != this->out_names.size()) {
    throw std::runtime_error(
        "interp_reconstruct: returned " + std::to_string(ret.size()) +
        " values, expected " + std::to_string(this->out_names.size()));
  }

  if (Rf_isNull(ret.names())) {
    return Rcpp::as<std::vector<double>>(ret);
  }

  const auto ret_names = Rcpp::as<std::vector<std::string>>(ret.names());
  std::vector<double> output(this->out_names.size());

  for (std::size_t i = 0; i < this->out_names.size(); i++) {
    const auto it =
        std::find(ret_names.begin(), ret_names.end(), this->out_names[i]);
    if (it == ret_names.end()) {
      throw std::runtime_error("interp_reconstruct: missing output '" +
                               this->out_names[i] + "'");
    }
    output[i] = ret[it - ret_names.begin()];
  }

  return output;
}

void InterpolationModule::resultsToWP(std::vector<double> &work_package) const {
  for (uint32_t i = 0; i < interp_result.status.size(); i++) {
    if (interp_result.status[i] == RES_OK) {
      const std::size_t length =
          interp_result.results[i].end() - interp_result.results[i].begin();
      std::copy(interp_result.results[i].begin(),
                interp_result.results[i].end(),
                work_package.begin() + (length * i));
    }
  }
}

} // namespace poet
