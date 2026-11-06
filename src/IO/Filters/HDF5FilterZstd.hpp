#pragma once

#include <poet.hpp>

#ifdef POET_HAVE_ZSTD

#include <highfive/highfive.hpp>
#include <H5Zpublic.h>

#define H5Z_FILTER_ZSTD 32015

namespace poet {

void registerZstdFilter();

struct HDF5Zstd {
  unsigned int level{3};

  void apply(hid_t dcpl_id) const {
    registerZstdFilter();
    unsigned int cd_values[1] = {level};
    if (H5Pset_filter(dcpl_id, H5Z_FILTER_ZSTD, H5Z_FLAG_OPTIONAL, 1, cd_values) < 0) {
      throw std::runtime_error("Failed to apply Zstandard filter to HDF5 dataset");
    }
  }
};

} // namespace poet

#endif // POET_HAVE_ZSTD

