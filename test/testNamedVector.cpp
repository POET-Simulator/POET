#include <Rcpp.h>
#include <cstddef>
#include <gtest/gtest.h>
#include <vector>

#include <Base/RInsidePOET.hpp>
#include <DataStructures/NamedVector.hpp>

#include "testDataStructures.hpp"

class NamedVectorTest : public ::testing::Test {
protected:
  void SetUp() override {
    poet::RInsidePOET &R = poet::RInsidePOET::getInstance();
    R["sourcefile"] = RInside_source_file;
    R.parseEval("source(sourcefile)");
  }

  const std::vector<std::string> names{"H", "O", "Ca"};
  const std::vector<double> values{0.1, 0.2, 0.3};
};

TEST_F(NamedVectorTest, SexpConversion) {
  poet::RInsidePOET &R = poet::RInsidePOET::getInstance();
  poet::NamedVector<double> nv(names, values);

  R["test"] = nv;

  const Rcpp::NumericVector R_value = R.parseEval("test");
  const Rcpp::CharacterVector R_names = R_value.names();

  const poet::NamedVector<double> nv_constructed = R["test"];

  ASSERT_EQ(static_cast<std::size_t>(R_value.size()), values.size());
  for (std::size_t i = 0; i < values.size(); i++) {
    EXPECT_EQ(R_value[i], values[i]);
    EXPECT_EQ(std::string(R_names[i]), names[i]);
    EXPECT_EQ(nv_constructed[i], values[i]);
    EXPECT_EQ(nv_constructed.getNames()[i], names[i]);
  }
}

TEST_F(NamedVectorTest, ApplyRFunctionSetToZero) {
  poet::NamedVector<double> nv(names, values);
  poet::DEFunc to_call("simple_named_vec");
  nv = to_call(nv);

  EXPECT_EQ(nv[2], 0);
}

TEST_F(NamedVectorTest, ApplyRFunctionSecondNamedVector) {
  poet::NamedVector<double> nv(names, values);
  poet::DEFunc to_call("extended_named_vec");

  const std::vector<std::string> second_names{"C", "H", "Mg"};
  const std::vector<double> second_values{0, 1, 2};

  poet::NamedVector<double> second_nv(second_names, second_values);

  nv = to_call(nv, second_nv);

  EXPECT_EQ(nv[0], 1.1);
}

TEST_F(NamedVectorTest, ApplyRFunctionCheckIfZero) {
  poet::NamedVector<double> nv(names, values);
  poet::DEFunc to_call("bool_named_vec");

  EXPECT_FALSE(Rcpp::as<bool>(to_call(nv)));
}
