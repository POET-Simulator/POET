#include "IO/Datatypes.hpp"
#include "IO/HDF5Functions.hpp"
#include "IO/HDF5Reader.hpp"
#include "IO/HDF5Writer.hpp"
#include "IO/XDMFWriter.hpp"
#include "DataStructures/Field.hpp"

#include <gtest/gtest.h>
#include <filesystem>

namespace poet {

class HDF5IOTest : public ::testing::Test {
protected:
  void SetUp() override {
    test_dir_ = std::filesystem::temp_directory_path() / "poet_hdf5_test";
    std::filesystem::create_directories(test_dir_);
  }

  void TearDown() override {
    std::filesystem::remove_all(test_dir_);
  }

  std::filesystem::path test_dir_;
};

TEST_F(HDF5IOTest, CheckpointRoundtrip) {
  std::vector<std::string> chem_names = {"C1", "C2"};
  std::vector<std::vector<double>> chem_data = {{1.5, 2.5, 3.5, 4.5}, {10.0, 20.0, 30.0, 40.0}};
  Field chem_field(4, chem_data, chem_names);

  std::vector<std::string> trans_names = {"T1"};
  std::vector<std::vector<double>> trans_data = {{0.1, 0.2, 0.3, 0.4}};
  Field trans_field(4, trans_data, trans_names);

  Checkpoint_s original{
      .chemField = chem_field,
      .transField = trans_field,
      .iteration = 42,
      .simTime = 123.456};

  std::string chk_file = (test_dir_ / "checkpoint_42.hdf5").string();
  EXPECT_EQ(write_checkpoint(chk_file, original), 0);
  EXPECT_TRUE(std::filesystem::exists(chk_file));

  // Create empty fields with matching prop structure to load into
  Field chem_load(4, chem_data, chem_names);
  Field trans_load(4, trans_data, trans_names);
  Checkpoint_s loaded{
      .chemField = chem_load,
      .transField = trans_load,
      .iteration = 0,
      .simTime = 0.0};

  EXPECT_EQ(read_checkpoint(chk_file, loaded), 0);
  EXPECT_EQ(loaded.iteration, 42u);
  EXPECT_DOUBLE_EQ(loaded.simTime, 123.456);
  EXPECT_EQ(loaded.chemField["C1"], chem_data[0]);
  EXPECT_EQ(loaded.chemField["C2"], chem_data[1]);
  EXPECT_EQ(loaded.transField["T1"], trans_data[0]);
}

TEST_F(HDF5IOTest, HDF5AndXDMFWriter) {
  std::string h5_path = (test_dir_ / "output.h5").string();
  std::string xdmf_path = (test_dir_ / "output.xdmf").string();

  uint32_t rows = 2;
  uint32_t cols = 2;

  HDF5Writer h5_writer(h5_path, rows, cols);
  XDMFWriter xdmf_writer(xdmf_path, "output.h5", 0.0, 0.0, 1.0, 1.0);

  std::vector<std::string> props = {"SpeciesA", "SpeciesB"};
  std::vector<std::vector<double>> data = {{1.0, 2.0, 3.0, 4.0}, {5.0, 6.0, 7.0, 8.0}};
  Field f(4, data, props);

  h5_writer.addIteration(1, 10.0, f);
  xdmf_writer.addIteration(1, 10.0, props, rows, cols);

  h5_writer.writeTimings(10.0, 5.0, 2.0, {0.1}, {4.0});
  xdmf_writer.save();

  EXPECT_TRUE(std::filesystem::exists(h5_path));
  EXPECT_TRUE(std::filesystem::exists(xdmf_path));
  EXPECT_GT(std::filesystem::file_size(h5_path), 0u);
  EXPECT_GT(std::filesystem::file_size(xdmf_path), 0u);
}

TEST_F(HDF5IOTest, ReadGeneratedBenchmarkHDF5) {
  std::string bench_file = "bench/barite/barite_200.h5";
  if (std::filesystem::exists(bench_file)) {
    SimulationInitData init_data = HDF5Reader::readInitFile(bench_file);
    EXPECT_GT(init_data.n_rows * init_data.n_cols, 0u);
    EXPECT_FALSE(init_data.diffusion_init.transport_names.empty());
    EXPECT_FALSE(init_data.chemistry_init.database.empty());
  }
}

} // namespace poet

