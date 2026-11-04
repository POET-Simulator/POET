#include "IO/Datatypes.hpp"
#include "IO/HDF5Functions.hpp"
#include "IO/HDF5Reader.hpp"
#include "IO/HDF5Writer.hpp"
#include "IO/XDMFWriter.hpp"
#include "DataStructures/Field.hpp"

#include <gtest/gtest.h>
#include <filesystem>
#include <fstream>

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

TEST_F(HDF5IOTest, MultiIterationAndInitialState) {
  std::string h5_path = (test_dir_ / "multi_output.h5").string();
  std::string xdmf_path = (test_dir_ / "multi_output.xdmf").string();

  uint32_t rows = 2;
  uint32_t cols = 2;

  HDF5Writer h5_writer(h5_path, rows, cols);
  XDMFWriter xdmf_writer(xdmf_path, "multi_output.h5", 0.0, 0.0, 1.0, 1.0);

  std::vector<std::string> props = {"Ba", "Cl"};
  std::vector<std::vector<double>> d0 = {{1.0, 2.0, 3.0, 4.0}, {5.0, 6.0, 7.0, 8.0}};
  std::vector<std::vector<double>> d1 = {{1.1, 2.1, 3.1, 4.1}, {5.1, 6.1, 7.1, 8.1}};
  std::vector<std::vector<double>> d2 = {{1.2, 2.2, 3.2, 4.2}, {5.2, 6.2, 7.2, 8.2}};

  Field f0(4, d0, props);
  Field f1(4, d1, props);
  Field f2(4, d2, props);

  // Iteration 0 (initial state)
  h5_writer.addIteration(0, 0.0, f0);
  xdmf_writer.addIteration(0, 0.0, props, rows, cols);

  // Iteration 1
  h5_writer.addIteration(1, 50.0, f1);
  xdmf_writer.addIteration(1, 50.0, props, rows, cols);

  // Iteration 2
  h5_writer.addIteration(2, 100.0, f2);
  xdmf_writer.addIteration(2, 100.0, props, rows, cols);

  h5_writer.writeTimings(100.0, 10.0, 5.0, {0.2}, {8.0});
  xdmf_writer.save();

  EXPECT_TRUE(std::filesystem::exists(h5_path));
  EXPECT_TRUE(std::filesystem::exists(xdmf_path));

  HighFive::File file(h5_path, HighFive::File::ReadOnly);
  EXPECT_TRUE(file.exist("iteration_0"));
  EXPECT_TRUE(file.exist("iteration_1"));
  EXPECT_TRUE(file.exist("iteration_2"));

  auto g0 = file.getGroup("iteration_0");
  double t0 = 0.0;
  double sim_t0 = 0.0;
  uint32_t it0 = 999;
  g0.getAttribute("Time").read(t0);
  g0.getAttribute("sim_time").read(sim_t0);
  g0.getAttribute("Iteration").read(it0);
  EXPECT_DOUBLE_EQ(t0, 0.0);
  EXPECT_DOUBLE_EQ(sim_t0, 0.0);
  EXPECT_EQ(it0, 0u);

  auto g1 = file.getGroup("iteration_1");
  double t1 = 0.0;
  double sim_t1 = 0.0;
  uint32_t it1 = 999;
  g1.getAttribute("Time").read(t1);
  g1.getAttribute("sim_time").read(sim_t1);
  g1.getAttribute("Iteration").read(it1);
  EXPECT_DOUBLE_EQ(t1, 50.0);
  EXPECT_DOUBLE_EQ(sim_t1, 50.0);
  EXPECT_EQ(it1, 1u);

  auto g2 = file.getGroup("iteration_2");
  double t2 = 0.0;
  double sim_t2 = 0.0;
  uint32_t it2 = 999;
  g2.getAttribute("Time").read(t2);
  g2.getAttribute("sim_time").read(sim_t2);
  g2.getAttribute("Iteration").read(it2);
  EXPECT_DOUBLE_EQ(t2, 100.0);
  EXPECT_DOUBLE_EQ(sim_t2, 100.0);
  EXPECT_EQ(it2, 2u);

  auto timings = file.getGroup("Timings");
  EXPECT_TRUE(timings.exist("Iterations"));
  EXPECT_TRUE(timings.exist("SimTimes"));

  std::vector<uint32_t> saved_iters;
  std::vector<double> saved_times;
  timings.getDataSet("Iterations").read(saved_iters);
  timings.getDataSet("SimTimes").read(saved_times);

  EXPECT_EQ(saved_iters, (std::vector<uint32_t>{0, 1, 2}));
  EXPECT_EQ(saved_times, (std::vector<double>{0.0, 50.0, 100.0}));

  // Check XDMF XML contents
  std::ifstream xdmf_in(xdmf_path);
  std::string xdmf_str((std::istreambuf_iterator<char>(xdmf_in)),
                       std::istreambuf_iterator<char>());
  EXPECT_NE(xdmf_str.find("iteration_0"), std::string::npos);
  EXPECT_NE(xdmf_str.find("iteration_1"), std::string::npos);
  EXPECT_NE(xdmf_str.find("iteration_2"), std::string::npos);
  EXPECT_NE(xdmf_str.find("Time Value=\"0.000000\""), std::string::npos);
  EXPECT_NE(xdmf_str.find("Time Value=\"50.000000\""), std::string::npos);
  EXPECT_NE(xdmf_str.find("Time Value=\"100.000000\""), std::string::npos);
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

