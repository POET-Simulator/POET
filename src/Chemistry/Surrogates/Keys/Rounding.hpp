#ifndef POET_SURROGATES_ROUNDING_HPP_
#define POET_SURROGATES_ROUNDING_HPP_

/**
 * @file Rounding.hpp
 * @brief Scientific rounding algorithms for chemical concentration keys.
 * @author POET Development Team
 * @date 2026
 */

#include "LookupKey.hpp"

#include <cmath>
#include <cstdint>

namespace poet {

constexpr std::int8_t AQUEOUS_EXP = -13;

/**
 * @class IRounding
 * @brief Base interface for rounding strategies.
 */
template <typename Input, typename Output, typename ConvertTo = double>
class IRounding {
public:
  virtual ~IRounding() = default;
  virtual Output round(const Input &, std::uint32_t signif) const = 0;
  virtual ConvertTo convert(const Output &) const = 0;
};

/**
 * @class DHT_Rounder
 * @brief Scientific rounder creating packed Lookup_Keyelement values for DHT indexing.
 */
class DHT_Rounder {
public:
  Lookup_Keyelement round(const double &value, std::uint32_t signif, bool is_ho) const {
    if (std::isnan(value)) {
      return {.sc_notation = Lookup_SC_notation::nan()};
    }

    std::int8_t exp = static_cast<std::int8_t>(std::floor(std::log10(std::fabs(value))));

    if (!is_ho) {
      if (exp < AQUEOUS_EXP) {
        return {.sc_notation = {0, 0}};
      }

      std::int8_t diff = exp - signif + 1;
      if (diff < AQUEOUS_EXP) {
        signif -= (AQUEOUS_EXP - diff);
      }
    }

    Lookup_Keyelement elem;
    elem.sc_notation.exp = exp;
    elem.sc_notation.significant = static_cast<std::int64_t>(value * std::pow(10, signif - exp - 1));

    return elem;
  }

  double convert(const Lookup_Keyelement &key_elem) const {
    std::int32_t normalized_exp = static_cast<std::int32_t>(
        -std::log10(std::fabs(key_elem.sc_notation.significant)));
    normalized_exp += key_elem.sc_notation.exp;
    return key_elem.sc_notation.significant * std::pow(10.0, normalized_exp);
  }
};

/**
 * @class PHT_Rounder
 * @brief Coarser rounder for proximity bucket grouping.
 */
class PHT_Rounder : public IRounding<Lookup_Keyelement, Lookup_Keyelement> {
public:
  Lookup_Keyelement round(const Lookup_Keyelement &value, std::uint32_t signif) const override {
    Lookup_Keyelement new_val = value;

    if (value.sc_notation.isnan()) {
      return {.sc_notation = Lookup_SC_notation::nan()};
    }

    if (signif == 0) {
      return {.sc_notation = {0, static_cast<int16_t>(value > 0)}};
    }

    std::uint32_t diff_signif =
        static_cast<std::uint32_t>(
            std::ceil(std::log10(std::abs(value.sc_notation.significant)))) -
        signif;

    new_val.sc_notation.significant = static_cast<int64_t>(
        value.sc_notation.significant / std::pow(10.0, diff_signif));

    if (new_val.sc_notation.significant == 0) {
      new_val.sc_notation.exp = 0;
    }

    return new_val;
  }

  double convert(const Lookup_Keyelement &key_elem) const override {
    std::int32_t normalized_exp = static_cast<std::int32_t>(
        -std::log10(std::fabs(key_elem.sc_notation.significant)));
    normalized_exp += key_elem.sc_notation.exp;
    return key_elem.sc_notation.significant * std::pow(10.0, normalized_exp);
  }
};

} // namespace poet

#endif // POET_SURROGATES_ROUNDING_HPP_
