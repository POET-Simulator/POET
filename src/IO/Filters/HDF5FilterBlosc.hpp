#pragma once

#include <poet.hpp>

#ifdef POET_HAVE_BLOSC

#include <highfive/highfive.hpp>
#include <H5Zpublic.h>

#define H5Z_FILTER_BLOSC 32001

namespace poet {

void registerBloscFilter();

struct HDF5Blosc {
  unsigned int level{3};

  void apply(hid_t dcpl_id) const {
    registerBloscFilter();
    // Parameters:
    // cd_values[0]: 0 (reserved)
    // cd_values[1]: 0 (reserved)
    // cd_values[2]: type size (8 bytes for double)
    // cd_values[3]: chunk size in bytes (0 = let filter detect)
    // cd_values[4]: clevel (1-9)
    // cd_values[5]: doshuffle (1 = byte shuffle)
    // cd_values[6]: compcode (5 = zstd compressor in blosc)
    unsigned int cd_values[7] = {0, 0, 8, 0, level, 1, 5};
    if (H5Pset_filter(dcpl_id, H5Z_FILTER_BLOSC, H5Z_FLAG_OPTIONAL, 7, cd_values) < 0) {
      throw std::runtime_error("Failed to apply Blosc filter to HDF5 dataset");
    }
  }
};

} // namespace poet

#endif // POET_HAVE_BLOSC

