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

  HighFive::File file(h5_path, HighFive::File::ReadOnly);
  EXPECT_TRUE(file.exist("Species"));
  EXPECT_TRUE(file.exist("Meta"));
  EXPECT_TRUE(file.getGroup("Species").exist("SpeciesA"));
  EXPECT_TRUE(file.getGroup("Species").exist("SpeciesB"));

  auto dsA = file.getGroup("Species").getDataSet("SpeciesA");
  EXPECT_EQ(dsA.getDimensions(), (std::vector<size_t>{1, 2, 2}));

  // Verify XDMF XML contents
  std::ifstream xdmf_in(xdmf_path);
  std::string xdmf_str((std::istreambuf_iterator<char>(xdmf_in)),
                       std::istreambuf_iterator<char>());
  EXPECT_NE(xdmf_str.find("ItemType=\"HyperSlab\""), std::string::npos);
  EXPECT_NE(xdmf_str.find("output.h5:/Species/SpeciesA"), std::string::npos);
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
  EXPECT_TRUE(file.exist("Species"));
  EXPECT_TRUE(file.exist("Meta"));
  EXPECT_TRUE(file.exist("Timings"));

  auto speciesGroup = file.getGroup("Species");
  EXPECT_TRUE(speciesGroup.exist("Ba"));
  EXPECT_TRUE(speciesGroup.exist("Cl"));

  auto baDS = speciesGroup.getDataSet("Ba");
  EXPECT_EQ(baDS.getDimensions(), (std::vector<size_t>{3, 2, 2}));

  // Read slice for iteration 1 (offset 1, count 1 2 2)
  std::vector<double> ba_iter1(4);
  baDS.select({1, 0, 0}, {1, 2, 2}).read_raw(ba_iter1.data());
  EXPECT_DOUBLE_EQ(ba_iter1[0], 1.1);
  EXPECT_DOUBLE_EQ(ba_iter1[1], 2.1);
  EXPECT_DOUBLE_EQ(ba_iter1[2], 3.1);
  EXPECT_DOUBLE_EQ(ba_iter1[3], 4.1);

  auto metaGroup = file.getGroup("Meta");
  EXPECT_TRUE(metaGroup.exist("Iterations"));
  EXPECT_TRUE(metaGroup.exist("Timesteps"));

  std::vector<uint32_t> meta_iters;
  std::vector<double> meta_times;
  metaGroup.getDataSet("Iterations").read(meta_iters);
  metaGroup.getDataSet("Timesteps").read(meta_times);

  EXPECT_EQ(meta_iters, (std::vector<uint32_t>{0, 1, 2}));
  EXPECT_EQ(meta_times, (std::vector<double>{0.0, 50.0, 100.0}));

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
  EXPECT_NE(xdmf_str.find("ItemType=\"HyperSlab\""), std::string::npos);
  EXPECT_NE(xdmf_str.find("multi_output.h5:/Species/Ba"), std::string::npos);
}

TEST_F(HDF5IOTest, OneDimensionalGridOutput) {
  std::string h5_path = (test_dir_ / "output_1d.h5").string();
  std::string xdmf_path = (test_dir_ / "output_1d.xdmf").string();

  uint32_t cells = 4;
  HDF5Writer h5_writer(h5_path, cells);
  XDMFWriter xdmf_writer(xdmf_path, "output_1d.h5", {0.0}, {0.5});

  std::vector<std::string> props = {"Tracer"};
  std::vector<std::vector<double>> d0 = {{10.0, 20.0, 30.0, 40.0}};
  std::vector<std::vector<double>> d1 = {{15.0, 25.0, 35.0, 45.0}};

  Field f0(4, d0, props);
  Field f1(4, d1, props);

  h5_writer.addIteration(0, 0.0, f0);
  xdmf_writer.addIteration(0, 0.0, props, cells);

  h5_writer.addIteration(1, 1.0, f1);
  xdmf_writer.addIteration(1, 1.0, props, cells);

  xdmf_writer.save();

  HighFive::File file(h5_path, HighFive::File::ReadOnly);
  EXPECT_TRUE(file.exist("Species"));
  auto ds = file.getGroup("Species").getDataSet("Tracer");
  EXPECT_EQ(ds.getDimensions(), (std::vector<size_t>{2, 4}));

  std::vector<double> slice1(4);
  ds.select({1, 0}, {1, 4}).read_raw(slice1.data());
  EXPECT_DOUBLE_EQ(slice1[0], 15.0);
  EXPECT_DOUBLE_EQ(slice1[3], 45.0);

  std::ifstream xdmf_in(xdmf_path);
  std::string xdmf_str((std::istreambuf_iterator<char>(xdmf_in)),
                       std::istreambuf_iterator<char>());
  EXPECT_NE(xdmf_str.find("1DCoRectMesh"), std::string::npos);
  EXPECT_NE(xdmf_str.find("output_1d.h5:/Species/Tracer"), std::string::npos);
}

#ifdef POET_HAVE_ZSTD
TEST_F(HDF5IOTest, ZstdCompressionRoundtrip) {
  std::string h5_path = (test_dir_ / "zstd_output.h5").string();
  HDF5Writer h5_writer(h5_path, 2, 2, CompressionType::ZSTD, 3);

  std::vector<std::string> props = {"ZstdSpec"};
  std::vector<std::vector<double>> d0 = {{100.5, 200.5, 300.5, 400.5}};
  Field f0(4, d0, props);

  h5_writer.addIteration(0, 0.0, f0);

  HighFive::File file(h5_path, HighFive::File::ReadOnly);
  EXPECT_TRUE(file.exist("Species"));
  auto ds = file.getGroup("Species").getDataSet("ZstdSpec");
  EXPECT_EQ(ds.getDimensions(), (std::vector<size_t>{1, 2, 2}));

  std::vector<double> read_val(4);
  ds.select({0, 0, 0}, {1, 2, 2}).read_raw(read_val.data());
  EXPECT_DOUBLE_EQ(read_val[0], 100.5);
  EXPECT_DOUBLE_EQ(read_val[3], 400.5);
}
#endif

#ifdef POET_HAVE_BLOSC
TEST_F(HDF5IOTest, BloscCompressionRoundtrip) {
  std::string h5_path = (test_dir_ / "blosc_output.h5").string();
  HDF5Writer h5_writer(h5_path, 2, 2, CompressionType::BLOSC, 3);

  std::vector<std::string> props = {"BloscSpec"};
  std::vector<std::vector<double>> d0 = {{10.1, 20.2, 30.3, 40.4}};
  Field f0(4, d0, props);

  h5_writer.addIteration(0, 0.0, f0);

  HighFive::File file(h5_path, HighFive::File::ReadOnly);
  EXPECT_TRUE(file.exist("Species"));
  auto ds = file.getGroup("Species").getDataSet("BloscSpec");
  EXPECT_EQ(ds.getDimensions(), (std::vector<size_t>{1, 2, 2}));

  std::vector<double> read_val(4);
  ds.select({0, 0, 0}, {1, 2, 2}).read_raw(read_val.data());
  EXPECT_DOUBLE_EQ(read_val[0], 10.1);
  EXPECT_DOUBLE_EQ(read_val[3], 40.4);
}
#endif

TEST_F(HDF5IOTest, NoCompressionRoundtrip) {
  std::string h5_path = (test_dir_ / "none_output.h5").string();
  HDF5Writer h5_writer(h5_path, 2, 2, CompressionType::NONE);

  std::vector<std::string> props = {"RawSpec"};
  std::vector<std::vector<double>> d0 = {{1.0, 2.0, 3.0, 4.0}};
  Field f0(4, d0, props);

  h5_writer.addIteration(0, 0.0, f0);

  HighFive::File file(h5_path, HighFive::File::ReadOnly);
  EXPECT_TRUE(file.exist("Species"));
  auto ds = file.getGroup("Species").getDataSet("RawSpec");
  EXPECT_EQ(ds.getDimensions(), (std::vector<size_t>{1, 2, 2}));

  std::vector<double> read_val(4);
  ds.select({0, 0, 0}, {1, 2, 2}).read_raw(read_val.data());
  EXPECT_DOUBLE_EQ(read_val[0], 1.0);
  EXPECT_DOUBLE_EQ(read_val[3], 4.0);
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

