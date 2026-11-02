#ifndef POET_CORE_SURROGATE_SETUP_HELPER_HPP_
#define POET_CORE_SURROGATE_SETUP_HELPER_HPP_

#include "DataStructures/Field.hpp"

#include <algorithm>
#include <array>
#include <cstdint>
#include <mpi.h>
#include <set>
#include <string>
#include <vector>

namespace poet {
namespace detail {

inline std::vector<std::string> bcastSpeciesNames(const Field &field, int root,
                                                  MPI_Comm comm) {
  std::uint32_t n_elements = 0;
  std::uint32_t n_string_size = 0;

  int rank;
  MPI_Comm_rank(comm, &rank);
  const bool is_master = (root == rank);

  if (is_master) {
    n_elements = field.GetProps().size();
    MPI_Bcast(&n_elements, 1, MPI_UINT32_T, root, comm);

    for (std::uint32_t i = 0; i < n_elements; i++) {
      n_string_size = field.GetProps()[i].size();
      MPI_Bcast(&n_string_size, 1, MPI_UINT32_T, root, comm);
      MPI_Bcast(const_cast<char *>(field.GetProps()[i].c_str()), n_string_size,
                MPI_CHAR, root, comm);
    }
    return field.GetProps();
  }

  MPI_Bcast(&n_elements, 1, MPI_UINT32_T, root, comm);
  std::vector<std::string> species_names_out(n_elements);

  for (std::uint32_t i = 0; i < n_elements; i++) {
    MPI_Bcast(&n_string_size, 1, MPI_UINT32_T, root, comm);
    std::vector<char> recv_buf(n_string_size);
    MPI_Bcast(recv_buf.data(), n_string_size, MPI_CHAR, root, comm);
    species_names_out[i] = std::string(recv_buf.data(), n_string_size);
  }

  return species_names_out;
}

inline std::array<double, 2> bcastBaseTotals(Field &field, int root,
                                             MPI_Comm comm) {
  std::array<double, 2> base_totals{0.0, 0.0};

  int rank;
  MPI_Comm_rank(comm, &rank);
  const bool is_master = (root == rank);

  if (is_master) {
    const auto h_col = field["H"];
    const auto o_col = field["O"];

    base_totals[0] = *std::min_element(h_col.begin(), h_col.end());
    base_totals[1] = *std::min_element(o_col.begin(), o_col.end());
    MPI_Bcast(base_totals.data(), 2, MPI_DOUBLE, root, comm);
    return base_totals;
  }

  MPI_Bcast(base_totals.data(), 2, MPI_DOUBLE, root, comm);
  return base_totals;
}

inline bool bcastHasID(Field &field, int root, MPI_Comm comm) {
  bool has_id = false;

  int rank;
  MPI_Comm_rank(comm, &rank);
  const bool is_master = (root == rank);

  if (is_master) {
    const auto ID_field = field["ID"];
    std::set<double> unique_IDs(ID_field.begin(), ID_field.end());
    has_id = (unique_IDs.size() > 1);
    MPI_Bcast(&has_id, 1, MPI_C_BOOL, root, comm);
    return has_id;
  }

  MPI_Bcast(&has_id, 1, MPI_C_BOOL, root, comm);
  return has_id;
}

} // namespace detail
} // namespace poet

#endif // POET_CORE_SURROGATE_SETUP_HELPER_HPP_
