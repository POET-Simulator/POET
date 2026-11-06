#include "HDF5Filters.hpp"
#include "HDF5FilterZstd.hpp"
#include "HDF5FilterBlosc.hpp"

namespace poet {

void registerHDF5CompressionFilters() {
#ifdef POET_HAVE_ZSTD
  registerZstdFilter();
#endif
#ifdef POET_HAVE_BLOSC
  registerBloscFilter();
#endif
}

} // namespace poet

