#include "HDF5FilterBlosc.hpp"

#ifdef POET_HAVE_BLOSC

#include <H5Zdevelop.h>
#include <blosc.h>
#include <cstdlib>

namespace poet {

static size_t H5Z_filter_blosc(unsigned int flags, size_t cd_nelmts,
                               const unsigned int cd_values[], size_t nbytes,
                               size_t *buf_size, void **buf) {
  if (flags & H5Z_FLAG_REVERSE) {
    // Decompress
    size_t nbytes_out = 0, cbytes = 0, blocksize = 0;
    blosc_cbuffer_sizes(*buf, &nbytes_out, &cbytes, &blocksize);
    if (nbytes_out == 0) {
      return 0;
    }

    void *out_buf = std::malloc(nbytes_out);
    if (!out_buf) {
      return 0;
    }

    int status = blosc_decompress(*buf, out_buf, nbytes_out);
    if (status <= 0) {
      std::free(out_buf);
      return 0;
    }

    std::free(*buf);
    *buf = out_buf;
    *buf_size = nbytes_out;
    return nbytes_out;
  } else {
    // Compress
    size_t typesize = (cd_nelmts > 2 && cd_values[2] > 0) ? cd_values[2] : 8;
    int clevel = (cd_nelmts > 4) ? static_cast<int>(cd_values[4]) : 3;
    if (clevel < 1) clevel = 1;
    if (clevel > 9) clevel = 9;
    int doshuffle = (cd_nelmts > 5) ? static_cast<int>(cd_values[5]) : 1;
    int compcode = (cd_nelmts > 6) ? static_cast<int>(cd_values[6]) : 5;

    const char *compname = nullptr;
    if (blosc_compcode_to_compname(compcode, &compname) >= 0 && compname) {
      blosc_set_compressor(compname);
    }

    size_t max_size = nbytes + BLOSC_MAX_OVERHEAD;
    void *out_buf = std::malloc(max_size);
    if (!out_buf) {
      return 0;
    }

    int comp_size = blosc_compress(clevel, doshuffle, typesize, nbytes, *buf,
                                   out_buf, max_size);
    if (comp_size <= 0) {
      std::free(out_buf);
      return 0;
    }

    std::free(*buf);
    *buf = out_buf;
    *buf_size = max_size;
    return static_cast<size_t>(comp_size);
  }
}

static herr_t H5Z_blosc_set_local(hid_t dcpl_id, hid_t type_id, hid_t) {
  size_t typesize = H5Tget_size(type_id);
  if (typesize == 0) {
    return -1;
  }

  unsigned int flags = 0;
  size_t cd_nelmts = 7;
  unsigned int cd_values[7] = {0, 0, static_cast<unsigned int>(typesize), 0, 3, 1, 5};

  if (H5Pget_filter_by_id2(dcpl_id, H5Z_FILTER_BLOSC, &flags, &cd_nelmts,
                           cd_values, 0, nullptr, nullptr) >= 0) {
    cd_values[2] = static_cast<unsigned int>(typesize);
    H5Pmodify_filter(dcpl_id, H5Z_FILTER_BLOSC, flags, cd_nelmts, cd_values);
  }

  return 1;
}

static const H5Z_class2_t H5Z_BLOSC_CLASS = {
    H5Z_CLASS_T_VERS,
    H5Z_FILTER_BLOSC,
    1,
    1,
    "blosc",
    nullptr,
    H5Z_blosc_set_local,
    H5Z_filter_blosc
};

void registerBloscFilter() {
  static bool registered = false;
  if (!registered) {
    blosc_init();
    if (!H5Zfilter_avail(H5Z_FILTER_BLOSC)) {
      H5Zregister(&H5Z_BLOSC_CLASS);
    }
    registered = true;
  }
}

} // namespace poet

#endif // POET_HAVE_BLOSC
