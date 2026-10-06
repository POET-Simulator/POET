#include <gtest/gtest.h>
#include <Base/RInsidePOET.hpp>

int main(int argc, char **argv) {
  ::testing::InitGoogleTest(&argc, argv);
  // Initialize embedded R runtime once for tests that instantiate Rcpp objects
  poet::RInsidePOET::getInstance();
  return RUN_ALL_TESTS();
}
