#ifndef POET_SURROGATES_LOOKUP_KEY_HPP_
#define POET_SURROGATES_LOOKUP_KEY_HPP_

/**
 * @file LookupKey.hpp
 * @brief Representation of scientific notation keys and hashing for surrogate caches.
 * @author POET Development Team
 * @date 2026
 */

#include "Chemistry/Surrogates/DHT/HashFunctions.hpp"

#include <cstdint>
#include <cstring>
#include <vector>

namespace poet {

constexpr std::int8_t SC_NOTATION_EXPONENT_MASK = -128;
constexpr std::int64_t SC_NOTATION_SIGNIFICANT_MASK = 0xFFFFFFFFFFFF;

/**
 * @struct Lookup_SC_notation
 * @brief Scientific notation packing (8-bit exponent and 56-bit mantissa/significand).
 */
struct Lookup_SC_notation {
  std::int8_t exp : 8;
  std::int64_t significant : 56;

  constexpr static Lookup_SC_notation nan() {
    return {SC_NOTATION_EXPONENT_MASK, SC_NOTATION_SIGNIFICANT_MASK};
  }

  constexpr bool isnan() const {
    return !!(exp == SC_NOTATION_EXPONENT_MASK &&
              significant == SC_NOTATION_SIGNIFICANT_MASK);
  }
};

/**
 * @union Lookup_Keyelement
 * @brief Storage union allowing either double precision float or packed scientific notation.
 */
union Lookup_Keyelement {
  double fp_element;
  Lookup_SC_notation sc_notation;

  bool operator==(const Lookup_Keyelement &other) const {
    return std::memcmp(this, &other, sizeof(Lookup_Keyelement)) == 0;
  }

  template <typename T> bool operator>(const T &other) const {
    return this->sc_notation.significant > other;
  }
};

/**
 * @class LookupKey
 * @brief Multi-component key vector used to index DHT and PHT surrogate tables.
 */
class LookupKey : public std::vector<Lookup_Keyelement> {
public:
  using std::vector<Lookup_Keyelement>::vector;
};

/**
 * @struct LookupKeyHasher
 * @brief Functor to hash LookupKey using MurmurHash64A.
 */
struct LookupKeyHasher {
  std::uint64_t operator()(const LookupKey &k) const {
    const uint32_t key_size = static_cast<uint32_t>(k.size() * sizeof(Lookup_Keyelement));
    return poet::Murmur2_64A(key_size, k.data());
  }
};

} // namespace poet

#endif // POET_SURROGATES_LOOKUP_KEY_HPP_
