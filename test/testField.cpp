#include <Rcpp.h>
#include <cstddef>
#include <cstdint>
#include <gtest/gtest.h>
#include <string>
#include <vector>

#include <Base/RInsidePOET.hpp>
#include <DataStructures/Field.hpp>

#include "testDataStructures.hpp"

using namespace poet;

class FieldTest : public ::testing::Test {
protected:
  void SetUp() override {
    RInsidePOET &R = RInsidePOET::getInstance();
    R["sourcefile"] = RInside_source_file;
    R.parseEval("source(sourcefile)");
  }

  static constexpr uint32_t VEC_SIZE = 5;
  static constexpr uint32_t VEC_COUNT = 3;
  static constexpr double INIT_VAL = 1.0;

  const std::vector<std::string> names = {"C", "Ca", "Na"};

  Field createDefaultField() {
    std::vector<FieldColumn> init_values(
        names.size(), FieldColumn(VEC_SIZE, INIT_VAL));
    return Field(VEC_SIZE, init_values, names);
  }
};

TEST_F(FieldTest, InitializeWith2DVector) {
  std::vector<FieldColumn> init_values(
      names.size(), FieldColumn(VEC_SIZE, INIT_VAL));
  Field dut(VEC_SIZE, init_values, names);

  auto props = dut.GetProps();
  EXPECT_EQ(names.size(), props.size());

  const auto res = dut["C"];
  EXPECT_EQ(res.size(), VEC_SIZE);

  for (const auto &elem : res) {
    EXPECT_DOUBLE_EQ(elem, INIT_VAL);
  }
}

TEST_F(FieldTest, InitializeWith1DVector) {
  std::vector<double> init_values(VEC_SIZE * VEC_COUNT, INIT_VAL);
  Field dut(VEC_SIZE, init_values, names);

  auto props = dut.GetProps();
  EXPECT_EQ(names.size(), props.size());

  const auto res = dut["C"];
  EXPECT_EQ(res.size(), VEC_SIZE);

  for (const auto &elem : res) {
    EXPECT_DOUBLE_EQ(elem, INIT_VAL);
  }
}

TEST_F(FieldTest, ReturnVector) {
  Field dut = createDefaultField();
  std::vector<double> output = dut.AsVector();
  EXPECT_EQ(output.size(), VEC_SIZE * VEC_COUNT);
}

TEST_F(FieldTest, SexpReturn) {
  RInsidePOET &R = RInsidePOET::getInstance();
  Field dut = createDefaultField();

  R["test"] = dut.asSEXP();

  Field field_constructed = R.parseEval("test");
  Rcpp::DataFrame R_df = R.parseEval("test");
  Rcpp::CharacterVector R_names = R_df.names();

  for (std::size_t i = 0; i < VEC_COUNT; i++) {
    const auto r_values = Rcpp::as<std::vector<double>>(R_df[i]);
    EXPECT_EQ(r_values, dut[names[i]]);
    EXPECT_EQ(std::string(R_names[i]), names[i]);
    EXPECT_EQ(field_constructed[names[i]], dut[names[i]]);
  }
}

TEST_F(FieldTest, ApplyRFunctionSetNaToZero) {
  Field dut = createDefaultField();
  poet::DEFunc to_call("simple_field");
  Field field_proc = to_call(dut.asSEXP());

  EXPECT_EQ(field_proc["Na"], FieldColumn(dut.GetRequestedVecSize(), 0));
}

TEST_F(FieldTest, ApplyRFunctionAddTwoFields) {
  Field dut = createDefaultField();
  poet::DEFunc to_call("extended_field");
  Field field_proc = to_call(dut.asSEXP(), dut.asSEXP());

  EXPECT_EQ(field_proc["Na"],
            FieldColumn(dut.GetRequestedVecSize(), INIT_VAL + INIT_VAL));
}

TEST_F(FieldTest, CheckManipulationOfColumn) {
  Field dut = createDefaultField();
  constexpr double NEW_VAL = 2.0;
  std::vector<double> new_val_vec(VEC_SIZE, NEW_VAL);

  dut["C"] = new_val_vec;

  auto test_it = new_val_vec.begin();
  for (const auto &val : dut["C"]) {
    EXPECT_DOUBLE_EQ(val, *test_it);
    test_it++;
  }
}

TEST_F(FieldTest, CheckManipulatedValues1DVector) {
  Field dut = createDefaultField();
  constexpr double NEW_VAL = 2.0;
  std::vector<double> new_val_vec(VEC_SIZE, NEW_VAL);
  dut["C"] = new_val_vec;

  auto out_res = dut.AsVector();
  auto out_it = out_res.begin();

  for (uint32_t i = 0; i < VEC_SIZE; i++, out_it++) {
    EXPECT_DOUBLE_EQ(NEW_VAL, *out_it);
  }

  for (; out_it != out_res.end(); out_it++) {
    EXPECT_DOUBLE_EQ(INIT_VAL, *out_it);
  }
}

TEST_F(FieldTest, SetFromVectorReturnsCorrectFieldVector) {
  Field dut = createDefaultField();
  std::vector<double> new_field(VEC_SIZE * VEC_COUNT);

  for (uint32_t i = 0; i < VEC_COUNT; i++) {
    for (uint32_t j = 0; j < VEC_SIZE; j++) {
      new_field[j + (i * VEC_SIZE)] = (double)(i + 1) / (double)(j + 1);
    }
  }

  dut = new_field;
  auto ret_vec = dut.AsVector();

  auto ret_it = ret_vec.begin();
  auto new_it = new_field.begin();
  for (; ret_it != ret_vec.end(); ret_it++, new_it++) {
    EXPECT_DOUBLE_EQ(*ret_it, *new_it);
  }
}

TEST_F(FieldTest, GetSingleColumnWithNewValues) {
  Field dut = createDefaultField();
  std::vector<double> new_field(VEC_SIZE * VEC_COUNT);
  for (uint32_t i = 0; i < VEC_COUNT; i++) {
    for (uint32_t j = 0; j < VEC_SIZE; j++) {
      new_field[j + (i * VEC_SIZE)] = (double)(i + 1) / (double)(j + 1);
    }
  }
  dut = new_field;

  auto new_it = new_field.begin() + 2 * VEC_SIZE;
  auto ret_vec = dut["Na"];
  auto ret_it = ret_vec.begin();

  EXPECT_EQ(ret_vec.size(), VEC_SIZE);
  for (; ret_it != ret_vec.end(); ret_it++, new_it++) {
    EXPECT_DOUBLE_EQ(*ret_it, *new_it);
  }
}

TEST_F(FieldTest, OperatorCreatesNewElementAtEnd) {
  Field dut = createDefaultField();
  std::vector<double> mg_vec = {1, 2, 3, 4, 5};
  dut["Mg"] = mg_vec;

  auto new_props = dut.GetProps();
  EXPECT_EQ(new_props.size(), 4);
  EXPECT_EQ(new_props[3], "Mg");

  auto ret_vec = dut.As2DVector();
  auto mg_vec_it = mg_vec.begin();
  for (const auto &val : ret_vec[3]) {
    EXPECT_DOUBLE_EQ(val, *(mg_vec_it++));
  }
}

TEST_F(FieldTest, UpdateExistingFieldFromAnotherField) {
  Field dut = createDefaultField();
  constexpr double SOME_OTHER_VAL = -0.5;
  std::vector<std::string> some_other_props = {"Na", "Cl"};
  std::vector<double> some_other_values(
      VEC_SIZE * some_other_props.size(), SOME_OTHER_VAL);

  Field some_other_field(VEC_SIZE, some_other_values, some_other_props);
  dut.update(some_other_field);

  auto ret_vec = dut.As2DVector();
  auto ret_it = ret_vec.begin();

  for (const auto &prop : names) {
    const auto &curr_vec = *(ret_it++);
    for (const auto &val : curr_vec) {
      EXPECT_DOUBLE_EQ(prop == "Na" ? SOME_OTHER_VAL : INIT_VAL, val);
    }
  }
}
