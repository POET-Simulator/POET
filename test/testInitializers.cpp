#include <Init/ChemistryInitializer.hpp>
#include <Init/DiffusionInitializer.hpp>
#include <Init/GridInitializer.hpp>
#include <Transport/DiffusionConfig.hpp>

#include <gtest/gtest.h>

TEST(DiffusionInitializerTest, ColMajToRowMajScalar) {
  Rcpp::NumericVector scalar = {4.2};
  auto result = poet::DiffusionInitializer::colMajToRowMaj(scalar, 2, 3);
  ASSERT_EQ(result.size(), 6u);
  for (double val : result) {
    EXPECT_DOUBLE_EQ(val, 4.2);
  }
}

TEST(DiffusionInitializerTest, ColMajToRowMajMatrix) {
  // 2 rows, 3 cols
  Rcpp::NumericVector col_maj = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0};
  auto result = poet::DiffusionInitializer::colMajToRowMaj(col_maj, 3, 2);
  ASSERT_EQ(result.size(), 6u);

  // Matches alpha[i * n_rows + j] = vec[j * n_cols + i]
  EXPECT_DOUBLE_EQ(result[0], 1.0);
  EXPECT_DOUBLE_EQ(result[1], 4.0);
  EXPECT_DOUBLE_EQ(result[2], 2.0);
  EXPECT_DOUBLE_EQ(result[3], 5.0);
  EXPECT_DOUBLE_EQ(result[4], 3.0);
  EXPECT_DOUBLE_EQ(result[5], 6.0);
}

TEST(DiffusionInitializerTest, ColMajToRowMajDimensionMismatchThrows) {
  Rcpp::NumericVector invalid_vec = {1.0, 2.0, 3.0};
  EXPECT_THROW(poet::DiffusionInitializer::colMajToRowMaj(invalid_vec, 3, 3),
               std::runtime_error);
}

TEST(GridInitializerTest, MissingInputThrows) {
  Rcpp::List empty_list;
  EXPECT_THROW(poet::GridInitializer::initialize(empty_list),
               std::runtime_error);
}

TEST(GridInitializerTest, InvalidDimensionsThrows) {
  Rcpp::List grid_input;
  grid_input["pqc_in_string"] = "TITLE Test\nSOLUTION 1\nEND\n";
  grid_input["pqc_db_string"] = "SOLUTION_MASTER_SPECIES\n H H+ 0 H 1\n";
  
  // n_rows = 1, n_cols = 3 -> invalid format
  Rcpp::IntegerMatrix grid_def(1, 3);
  grid_input["grid_def"] = grid_def;
  grid_input["grid_size"] = Rcpp::NumericVector::create(1.0, 1.0);

  EXPECT_THROW(poet::GridInitializer::initialize(grid_input),
               std::runtime_error);
}

TEST(ChemistryInitializerTest, MissingSurrogateScriptThrows) {
  Rcpp::List chem_input;
  chem_input["ai_surrogate_input_script"] = "/non/existent/path/script.R";

  std::vector<int> pqc_ids = {1};
  EXPECT_THROW(poet::ChemistryInitializer::initialize(
                   chem_input, 100, "", "", false, false, pqc_ids),
               std::runtime_error);
}
