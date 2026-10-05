#include <gtest/gtest.h>

#include <Core/SimulationState.hpp>
#include <DataStructures/Field.hpp>

#include <stdexcept>
#include <string>
#include <vector>

using namespace poet;

class SimulationStateTest : public ::testing::Test {
protected:
  static constexpr uint32_t CELL_COUNT = 5;

  Field createTransportField() {
    std::vector<std::string> props = {"H", "O", "Ca"};
    std::vector<FieldColumn> columns = {
        FieldColumn(CELL_COUNT, 1.0), // H
        FieldColumn(CELL_COUNT, 2.0), // O
        FieldColumn(CELL_COUNT, 3.0)  // Ca
    };
    return Field(CELL_COUNT, columns, props);
  }

  Field createChemistryField() {
    std::vector<std::string> props = {"H", "O", "Ca", "pH", "pe"};
    std::vector<FieldColumn> columns = {
        FieldColumn(CELL_COUNT, 10.0), // H
        FieldColumn(CELL_COUNT, 20.0), // O
        FieldColumn(CELL_COUNT, 30.0), // Ca
        FieldColumn(CELL_COUNT, 7.0),  // pH (exclusive to chemistry)
        FieldColumn(CELL_COUNT, 4.0)   // pe (exclusive to chemistry)
    };
    return Field(CELL_COUNT, columns, props);
  }
};

TEST_F(SimulationStateTest, InitializationValid) {
  Field trans = createTransportField();
  Field chem = createChemistryField();

  SimulationState state(trans, chem);

  EXPECT_EQ(state.getCellCount(), CELL_COUNT);
  EXPECT_EQ(state.getTransportField().GetProps().size(), 3);
  EXPECT_EQ(state.getChemistryField().GetProps().size(), 5);

  EXPECT_TRUE(state.hasTransportSpecies("H"));
  EXPECT_TRUE(state.hasTransportSpecies("Ca"));
  EXPECT_FALSE(state.hasTransportSpecies("pH"));

  EXPECT_TRUE(state.hasChemistrySpecies("pH"));
  EXPECT_TRUE(state.hasChemistrySpecies("pe"));
}

TEST_F(SimulationStateTest, InitializationMismatchedDimensionsThrows) {
  Field trans = createTransportField();

  // Create chemistry field with different cell count
  std::vector<std::string> chem_props = {"H", "O"};
  std::vector<FieldColumn> chem_cols = {
      FieldColumn(CELL_COUNT + 1, 1.0),
      FieldColumn(CELL_COUNT + 1, 2.0)
  };
  Field mismatched_chem(CELL_COUNT + 1, chem_cols, chem_props);

  EXPECT_THROW(SimulationState(trans, mismatched_chem), std::invalid_argument);
}

TEST_F(SimulationStateTest, SyncTransportToChemistry) {
  Field trans = createTransportField(); // H=1, O=2, Ca=3
  Field chem = createChemistryField();   // H=10, O=20, Ca=30, pH=7, pe=4

  SimulationState state(trans, chem);
  state.syncTransportToChemistry();

  Field &updated_chem = state.getChemistryField();

  // Common species must have taken transport values
  for (uint32_t i = 0; i < CELL_COUNT; ++i) {
    EXPECT_DOUBLE_EQ(updated_chem["H"][i], 1.0);
    EXPECT_DOUBLE_EQ(updated_chem["O"][i], 2.0);
    EXPECT_DOUBLE_EQ(updated_chem["Ca"][i], 3.0);
    // Exclusive chemistry species must remain untouched
    EXPECT_DOUBLE_EQ(updated_chem["pH"][i], 7.0);
    EXPECT_DOUBLE_EQ(updated_chem["pe"][i], 4.0);
  }
}

TEST_F(SimulationStateTest, SyncChemistryToTransport) {
  Field trans = createTransportField(); // H=1, O=2, Ca=3
  Field chem = createChemistryField();   // H=10, O=20, Ca=30, pH=7, pe=4

  SimulationState state(trans, chem);
  state.syncChemistryToTransport();

  Field &updated_trans = state.getTransportField();

  // Transport should now have taken the chemistry values for matching species
  for (uint32_t i = 0; i < CELL_COUNT; ++i) {
    EXPECT_DOUBLE_EQ(updated_trans["H"][i], 10.0);
    EXPECT_DOUBLE_EQ(updated_trans["O"][i], 20.0);
    EXPECT_DOUBLE_EQ(updated_trans["Ca"][i], 30.0);
  }
}

TEST_F(SimulationStateTest, SelectiveSpeciesUpdate) {
  Field trans = createTransportField();
  Field chem = createChemistryField();
  SimulationState state(trans, chem);

  // Source field containing predictions for "Ca" and "pH"
  std::vector<std::string> pred_props = {"Ca", "pH"};
  std::vector<FieldColumn> pred_cols = {
      FieldColumn(CELL_COUNT, 99.9),
      FieldColumn(CELL_COUNT, 8.5)
  };
  Field source_field(CELL_COUNT, pred_cols, pred_props);

  state.updateSpecies({"Ca", "pH"}, source_field);

  Field &updated_chem = state.getChemistryField();
  for (uint32_t i = 0; i < CELL_COUNT; ++i) {
    EXPECT_DOUBLE_EQ(updated_chem["Ca"][i], 99.9);
    EXPECT_DOUBLE_EQ(updated_chem["pH"][i], 8.5);
    // Unaffected species
    EXPECT_DOUBLE_EQ(updated_chem["H"][i], 10.0);
    EXPECT_DOUBLE_EQ(updated_chem["O"][i], 20.0);
    EXPECT_DOUBLE_EQ(updated_chem["pe"][i], 4.0);
  }
}

TEST_F(SimulationStateTest, SelectiveSpeciesUpdateValidationThrows) {
  Field trans = createTransportField();
  Field chem = createChemistryField();
  SimulationState state(trans, chem);

  // Missing species in source
  std::vector<std::string> pred_props = {"Ca"};
  std::vector<FieldColumn> pred_cols = { FieldColumn(CELL_COUNT, 99.9) };
  Field source_field(CELL_COUNT, pred_cols, pred_props);

  EXPECT_THROW(state.updateSpecies({"Ca", "NonExistent"}, source_field),
               std::invalid_argument);

  // Wrong dimension in source
  Field wrong_dim_source(CELL_COUNT + 2,
                         {FieldColumn(CELL_COUNT + 2, 1.0)},
                         {"Ca"});
  EXPECT_THROW(state.updateSpecies({"Ca"}, wrong_dim_source),
               std::invalid_argument);
}
