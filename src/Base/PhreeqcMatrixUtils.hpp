#pragma once

#include "PhreeqcMatrix.hpp"

#include <array>
#include <cstddef>
#include <iostream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace poet {

using OptionalEssentials = PhreeqcMatrix::OptionalEssentials;

// pH and pe, the columns POET always had before pqc_optional_essentials
constexpr OptionalEssentials OPTIONAL_ESSENTIALS_DEFAULT =
    OptionalEssentials::pH | OptionalEssentials::pe;

// names of the optional essentials in pqc_optional_essentials
inline const std::array<std::pair<std::string, OptionalEssentials>, 6>
    OPTIONAL_ESSENTIALS_NAMES = {{{"SolVol", OptionalEssentials::SolVol},
                                  {"pH", OptionalEssentials::pH},
                                  {"pe", OptionalEssentials::pe},
                                  {"MassH2O", OptionalEssentials::MassH2O},
                                  {"Viscosity", OptionalEssentials::Viscosity},
                                  {"Density", OptionalEssentials::Density}}};

inline OptionalEssentials
optionalEssentialsFromNames(const std::vector<std::string> &names) {
  OptionalEssentials flags = OptionalEssentials::None;

  for (const auto &name : names) {
    bool found = false;
    for (const auto &[oe_name, oe] : OPTIONAL_ESSENTIALS_NAMES) {
      if (name == oe_name) {
        flags = flags | oe;
        found = true;
      }
    }
    if (!found) {
      throw std::runtime_error(
          "Unknown pqc_optional_essentials '" + name +
          "': use SolVol, pH, pe, MassH2O, Viscosity, Density");
    }
  }

  return flags;
}

inline std::vector<std::string>
optionalEssentialsToNames(OptionalEssentials flags) {
  std::vector<std::string> names;

  for (const auto &[oe_name, oe] : OPTIONAL_ESSENTIALS_NAMES) {
    if ((flags & oe) != OptionalEssentials::None) {
      names.push_back(oe_name);
    }
  }

  return names;
}

// print a vector as "  <label> (<n>): [a, b, c]"
template <typename T>
void printList(const std::string &label, const std::vector<T> &values) {
  std::cout << "  " << label << " (" << values.size() << "): [";
  for (std::size_t i = 0; i < values.size(); ++i) {
    std::cout << values[i] << (i + 1 < values.size() ? ", " : "");
  }
  std::cout << "]" << std::endl;
}

} // namespace poet
