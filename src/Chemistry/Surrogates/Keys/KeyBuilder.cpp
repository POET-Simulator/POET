#include "KeyBuilder.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace poet {

KeyBuilder::KeyBuilder(std::vector<std::int32_t> key_indices,
                       std::vector<uint32_t> signif_vector,
                       std::vector<uint32_t> prop_type_vector,
                       std::array<double, 2> base_totals,
                       bool has_het_ids)
    : key_indices_(std::move(key_indices)),
      signif_vector_(std::move(signif_vector)),
      prop_type_vector_(std::move(prop_type_vector)),
      base_totals_(base_totals),
      has_het_ids_(has_het_ids) {
  if (signif_vector_.size() < key_indices_.size()) {
    signif_vector_.resize(key_indices_.size(), 5);
  }
  if (prop_type_vector_.size() < key_indices_.size()) {
    prop_type_vector_.resize(key_indices_.size(), DHT_TYPE_DEFAULT);
  }
}

KeyBuilder::KeyBuilder(const std::vector<std::string> &key_species_names,
                       const std::vector<std::string> &all_species_names,
                       const std::vector<uint32_t> &signif_digits,
                       std::array<double, 2> base_totals,
                       bool has_het_ids)
    : key_species_names_(key_species_names),
      signif_vector_(signif_digits),
      base_totals_(base_totals),
      has_het_ids_(has_het_ids) {
  key_indices_.resize(key_species_names.size(), KEY_INPUT_CUSTOM);
  prop_type_vector_.resize(key_species_names.size(), DHT_TYPE_DEFAULT);

  for (std::size_t i = 0; i < key_species_names.size(); ++i) {
    const auto &name = key_species_names[i];
    auto it = std::find(all_species_names.begin(), all_species_names.end(), name);
    if (it != all_species_names.end()) {
      key_indices_[i] = static_cast<std::int32_t>(std::distance(all_species_names.begin(), it));
    }
    if (name == "H" || name == "O") {
      prop_type_vector_[i] = DHT_TYPE_TOTAL;
    } else if (name == "Charge") {
      prop_type_vector_[i] = DHT_TYPE_CHARGE;
    }
  }

  if (signif_vector_.size() < key_indices_.size()) {
    signif_vector_.resize(key_indices_.size(), 5);
  }
}

void KeyBuilder::setSignifVector(std::vector<uint32_t> signif_vec) {
  if (signif_vec.size() != key_indices_.size()) {
    throw std::runtime_error(
        "Significant vector size mismatches count of key elements.");
  }
  signif_vector_ = std::move(signif_vec);
}

LookupKey KeyBuilder::buildKey(const std::vector<double> &cell, double dt) const {
  const double c_zero_val = std::pow(10.0, AQUEOUS_EXP);
  const uint32_t key_count = static_cast<uint32_t>(key_indices_.size());

  LookupKey vecFuzz(key_count + 1 + (has_het_ids_ ? 1 : 0), {.0});
  DHT_Rounder rounder;

  std::size_t totals_i = 0;
  for (std::size_t i = 0; i < key_indices_.size(); i++) {
    if (key_indices_[i] == KEY_INPUT_CUSTOM) {
      continue;
    }
    const auto elem_idx = static_cast<std::size_t>(key_indices_[i]);
    if (elem_idx >= cell.size()) {
      continue;
    }

    double curr_key = cell[elem_idx];
    if (curr_key != 0.0) {
      if (curr_key < c_zero_val && prop_type_vector_[i] == DHT_TYPE_DEFAULT) {
        continue;
      }
      if (prop_type_vector_[i] == DHT_TYPE_TOTAL) {
        if (totals_i < base_totals_.size()) {
          curr_key -= base_totals_[totals_i++];
        }
      }
      vecFuzz[i] = rounder.round(curr_key, signif_vector_[i],
                                 prop_type_vector_[i] == DHT_TYPE_TOTAL);
    }
  }

  // add timestep to the end of the key as double value
  vecFuzz[key_count].fp_element = dt;
  if (has_het_ids_ && !cell.empty()) {
    vecFuzz[key_count + 1].fp_element = cell[0];
  }

  return vecFuzz;
}

} // namespace poet
