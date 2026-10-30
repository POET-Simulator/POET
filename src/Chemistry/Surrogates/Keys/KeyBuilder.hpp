#ifndef POET_SURROGATES_KEY_BUILDER_HPP_
#define POET_SURROGATES_KEY_BUILDER_HPP_

/**
 * @file KeyBuilder.hpp
 * @brief Key extraction, significant digit fuzzing, and assembly for surrogate lookups.
 * @author POET Development Team
 * @date 2026
 */

#include "Chemistry/ChemistryDefs.hpp"
#include "LookupKey.hpp"
#include "Rounding.hpp"

#include <array>
#include <cstdint>
#include <string>
#include <vector>

namespace poet {

/**
 * @class KeyBuilder
 * @brief Extracts chemical species from cell concentration vectors and constructs rounded LookupKeys.
 */
class KeyBuilder {
public:
  static constexpr std::int32_t KEY_INPUT_CUSTOM = -2147483648;

  /**
   * @brief Construct a new KeyBuilder.
   *
   * @param key_indices Mapping of key slots to indices in cell data vectors.
   * @param signif_vector Number of significant digits per key element.
   * @param prop_type_vector Property types (default, charge, total H/O).
   * @param base_totals Baseline H and O minimums to subtract for totals.
   * @param has_het_ids True if cell[0] contains a heterogeneity material ID.
   */
  KeyBuilder(std::vector<std::int32_t> key_indices,
             std::vector<uint32_t> signif_vector,
             std::vector<uint32_t> prop_type_vector,
             std::array<double, 2> base_totals = {0.0, 0.0},
             bool has_het_ids = false);

  /**
   * @brief Construct KeyBuilder automatically mapping species names.
   */
  KeyBuilder(const std::vector<std::string> &key_species_names,
             const std::vector<std::string> &all_species_names,
             const std::vector<uint32_t> &signif_digits,
             std::array<double, 2> base_totals = {0.0, 0.0},
             bool has_het_ids = false);

  /**
   * @brief Access the key species names.
   */
  const std::vector<std::string> &getKeySpecies() const { return key_species_names_; }

  /**
   * @brief Build a rounded LookupKey from cell concentration values and timestep dt.
   *
   * @param cell Full cell concentration vector.
   * @param dt Current timestep size in seconds.
   * @return LookupKey Compact rounded key ready for DHT/PHT hashing.
   */
  LookupKey buildKey(const std::vector<double> &cell, double dt) const;

  /**
   * @brief Total number of primary key elements (excluding dt and het_id).
   */
  uint32_t getKeyCount() const { return static_cast<uint32_t>(key_indices_.size()); }

  /**
   * @brief Access the key index mapping vector.
   */
  const std::vector<std::int32_t> &getKeyIndices() const { return key_indices_; }

  /**
   * @brief Access the significant digits vector.
   */
  const std::vector<uint32_t> &getSignifVector() const { return signif_vector_; }

  /**
   * @brief Update the significant digits vector.
   */
  void setSignifVector(std::vector<uint32_t> signif_vec);

  /**
   * @brief Set the baseline totals for H and O subtraction.
   */
  void setBaseTotals(double tot_h, double tot_o) {
    base_totals_ = {tot_h, tot_o};
  }

  /**
   * @brief Retrieve the baseline totals for H and O.
   */
  const std::array<double, 2> &getBaseTotals() const { return base_totals_; }

private:
  std::vector<std::string> key_species_names_;
  std::vector<std::int32_t> key_indices_;
  std::vector<uint32_t> signif_vector_;
  std::vector<uint32_t> prop_type_vector_;
  std::array<double, 2> base_totals_{0.0, 0.0};
  bool has_het_ids_{false};
};

} // namespace poet

#endif // POET_SURROGATES_KEY_BUILDER_HPP_
