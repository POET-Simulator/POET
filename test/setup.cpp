#include <Base/RInsidePOET.hpp>
#include <gtest/gtest.h>
#include <mpi.h>

int main(int argc, char **argv) {
  int initialized = 0;
  MPI_Initialized(&initialized);
  if (!initialized) {
    MPI_Init(&argc, &argv);
  }

  // Ensure R runtime singleton is initialized before any tests run
  poet::RInsidePOET::getInstance();

  ::testing::InitGoogleTest(&argc, argv);
  int res = RUN_ALL_TESTS();

  int finalized = 0;
  MPI_Finalized(&finalized);
  if (!finalized) {
    MPI_Finalize();
  }

  return res;
}
