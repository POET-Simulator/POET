#include "HDF5FilterZstd.hpp"

#ifdef POET_HAVE_ZSTD

#include <H5Zdevelop.h>
#include <cstdlib>
#include <zstd.h>

namespace poet {

static size_t H5Z_filter_zstd(unsigned int flags, size_t cd_nelmts,
                              const unsigned int cd_values[], size_t nbytes,
                              size_t *buf_size, void **buf) {
  if (flags & H5Z_FLAG_REVERSE) {
    // Decompress
    unsigned long long orig_size = ZSTD_getFrameContentSize(*buf, nbytes);
    if (orig_size == ZSTD_CONTENTSIZE_ERROR) {
      return 0;
    }
    if (orig_size == ZSTD_CONTENTSIZE_UNKNOWN) {
      orig_size = (*buf_size > 0) ? (*buf_size * 4) : (nbytes * 4);
    }

    void *out_buf = std::malloc(orig_size);
    if (!out_buf) {
      return 0;
    }

    size_t dctx_res = ZSTD_decompress(out_buf, orig_size, *buf, nbytes);
    if (ZSTD_isError(dctx_res)) {
      std::free(out_buf);
      return 0;
    }

    std::free(*buf);
    *buf = out_buf;
    *buf_size = orig_size;
    return dctx_res;
  } else {
    // Compress
    int clevel = (cd_nelmts > 0) ? static_cast<int>(cd_values[0]) : 3;
    if (clevel < 1) clevel = 1;
    if (clevel > 19) clevel = 19;

    size_t max_size = ZSTD_compressBound(nbytes);
    void *out_buf = std::malloc(max_size);
    if (!out_buf) {
      return 0;
    }

    size_t comp_size = ZSTD_compress(out_buf, max_size, *buf, nbytes, clevel);
    if (ZSTD_isError(comp_size)) {
      std::free(out_buf);
      return 0;
    }

    std::free(*buf);
    *buf = out_buf;
    *buf_size = max_size;
    return comp_size;
  }
}

static htri_t H5Z_zstd_can_apply(hid_t, hid_t, hid_t) {
  return 1;
}

static herr_t H5Z_zstd_set_local(hid_t, hid_t, hid_t) {
  return 1;
}

static const H5Z_class2_t H5Z_ZSTD_CLASS = {
    H5Z_CLASS_T_VERS,
    H5Z_FILTER_ZSTD,
    1,
    1,
    "zstd",
    H5Z_zstd_can_apply,
    H5Z_zstd_set_local,
    H5Z_filter_zstd
};

void registerZstdFilter() {
  static bool registered = false;
  if (!registered) {
    if (!H5Zfilter_avail(H5Z_FILTER_ZSTD)) {
      H5Zregister(&H5Z_ZSTD_CLASS);
    }
    registered = true;
  }
}

} // namespace poet

#endif // POET_HAVE_ZSTD

