#include <gtest/gtest.h>

#include <Chemistry/ChemistryWorker.hpp>
#include <Chemistry/WorkDispatcher.hpp>

#include <numeric>
#include <vector>

using namespace poet;

TEST(WorkDispatcherTest, PartitioningExactMultiple) {
  auto sizes = WorkDispatcher::calculatePackageSizes(100, 25);
  ASSERT_EQ(sizes.size(), 4);
  for (uint32_t s : sizes) {
    EXPECT_EQ(s, 25);
  }
}

TEST(WorkDispatcherTest, PartitioningBalanced) {
  auto sizes = WorkDispatcher::calculatePackageSizes(105, 25);
  ASSERT_EQ(sizes.size(), 5);
  for (uint32_t s : sizes) {
    EXPECT_EQ(s, 21);
  }

  uint32_t sum = std::accumulate(sizes.begin(), sizes.end(), 0u);
  EXPECT_EQ(sum, 105);
}

TEST(WorkDispatcherTest, PartitioningFixedRemainder) {
  auto sizes = WorkDispatcher::calculatePackageSizes(105, 25, false);
  ASSERT_EQ(sizes.size(), 5);
  EXPECT_EQ(sizes[0], 25);
  EXPECT_EQ(sizes[1], 25);
  EXPECT_EQ(sizes[2], 25);
  EXPECT_EQ(sizes[3], 25);
  EXPECT_EQ(sizes[4], 5);

  uint32_t sum = std::accumulate(sizes.begin(), sizes.end(), 0u);
  EXPECT_EQ(sum, 105);
}

TEST(WorkDispatcherTest, PartitioningEdgeCases) {
  EXPECT_TRUE(WorkDispatcher::calculatePackageSizes(0, 10).empty());

  auto single = WorkDispatcher::calculatePackageSizes(1, 10);
  ASSERT_EQ(single.size(), 1);
  EXPECT_EQ(single[0], 1);

  auto smaller = WorkDispatcher::calculatePackageSizes(50, 100);
  ASSERT_EQ(smaller.size(), 1);
  EXPECT_EQ(smaller[0], 50);

  auto zero_target = WorkDispatcher::calculatePackageSizes(50, 0);
  ASSERT_EQ(zero_target.size(), 1);
  EXPECT_EQ(zero_target[0], 50);
}

TEST(WorkDispatcherTest, FieldShuffleAndUnshuffleRoundtrip) {
  constexpr uint32_t N_CELLS = 12;
  constexpr uint32_t N_PROPS = 3;
  constexpr uint32_t WP_COUNT = 3;

  std::vector<double> original_field(N_CELLS * N_PROPS);
  for (uint32_t i = 0; i < original_field.size(); ++i) {
    original_field[i] = static_cast<double>(i) * 1.5 + 0.1;
  }

  // Shuffle column-major -> package-interleaved
  auto shuffled =
      WorkDispatcher::shuffleField(original_field, N_CELLS, N_PROPS, WP_COUNT);
  EXPECT_EQ(shuffled.size(), original_field.size());

  // Shuffled buffer must not be identical to original if WP_COUNT > 1
  EXPECT_NE(shuffled, original_field);

  // Unshuffle -> must restore exact original data
  std::vector<double> restored;
  WorkDispatcher::unshuffleField(shuffled, N_CELLS, N_PROPS, WP_COUNT,
                                 restored);

  ASSERT_EQ(restored.size(), original_field.size());
  for (uint32_t i = 0; i < original_field.size(); ++i) {
    EXPECT_DOUBLE_EQ(restored[i], original_field[i]);
  }
}

TEST(WorkDispatcherTest, VectorShuffleAndUnshuffleRoundtrip) {
  constexpr uint32_t N_CELLS = 15;
  constexpr uint32_t WP_COUNT = 3;

  std::vector<int> original_vec(N_CELLS);
  for (uint32_t i = 0; i < N_CELLS; ++i) {
    original_vec[i] = static_cast<int>(i % 2); // alternating 0 and 1 flags
  }

  auto shuffled =
      WorkDispatcher::shuffleVector(original_vec, N_CELLS, WP_COUNT);
  EXPECT_EQ(shuffled.size(), original_vec.size());

  std::vector<int> restored;
  WorkDispatcher::unshuffleVector(shuffled, N_CELLS, WP_COUNT, restored);

  ASSERT_EQ(restored.size(), original_vec.size());
  for (uint32_t i = 0; i < N_CELLS; ++i) {
    EXPECT_EQ(restored[i], original_vec[i]);
  }
}

TEST(WorkDispatcherTest, BufferPackAndUnpackRoundtrip) {
  constexpr uint32_t CELL_COUNT = 4;
  constexpr uint32_t PROP_COUNT = 3;

  std::vector<double> cell_data = {
      1.0,  2.0,  3.0, // cell 0
      4.0,  5.0,  6.0, // cell 1
      7.0,  8.0,  9.0, // cell 2
      10.0, 11.0, 12.0 // cell 3
  };

  WorkPackageMetadata in_meta;
  in_meta.wp_size = CELL_COUNT;
  in_meta.iteration = 42;
  in_meta.dt = 120.5;
  in_meta.sim_time = 3600.0;
  in_meta.start_index = 8;

  auto buffer = WorkDispatcher::packBuffer(cell_data.data(), CELL_COUNT,
                                           PROP_COUNT, in_meta);
  EXPECT_EQ(buffer.size(),
            CELL_COUNT * PROP_COUNT + WorkDispatcher::BUFFER_OFFSET);

  std::vector<std::vector<double>> out_cells;
  WorkPackageMetadata out_meta;

  bool ok =
      WorkDispatcher::unpackBuffer(buffer, PROP_COUNT, out_cells, out_meta);
  ASSERT_TRUE(ok);

  EXPECT_EQ(out_meta.wp_size, in_meta.wp_size);
  EXPECT_EQ(out_meta.iteration, in_meta.iteration);
  EXPECT_DOUBLE_EQ(out_meta.dt, in_meta.dt);
  EXPECT_DOUBLE_EQ(out_meta.sim_time, in_meta.sim_time);
  EXPECT_EQ(out_meta.start_index, in_meta.start_index);

  ASSERT_EQ(out_cells.size(), CELL_COUNT);
  for (uint32_t i = 0; i < CELL_COUNT; ++i) {
    ASSERT_EQ(out_cells[i].size(), PROP_COUNT);
    for (uint32_t p = 0; p < PROP_COUNT; ++p) {
      EXPECT_DOUBLE_EQ(out_cells[i][p], cell_data[i * PROP_COUNT + p]);
    }
  }
}

TEST(WorkDispatcherTest, UnpackInvalidBufferFails) {
  std::vector<std::vector<double>> out_cells;
  WorkPackageMetadata out_meta;

  // Too short buffer
  std::vector<double> short_buffer = {1.0, 2.0};
  EXPECT_FALSE(
      WorkDispatcher::unpackBuffer(short_buffer, 3, out_cells, out_meta));

  // Prop count 0
  std::vector<double> buffer(10, 1.0);
  EXPECT_FALSE(WorkDispatcher::unpackBuffer(buffer, 0, out_cells, out_meta));

  // Non-multiple data length
  // 6 doubles total - 5 offset = 1 double data. prop_count = 2 -> 1 % 2 != 0
  std::vector<double> odd_buffer(6, 1.0);
  EXPECT_FALSE(
      WorkDispatcher::unpackBuffer(odd_buffer, 2, out_cells, out_meta));
}

TEST(ChemistryWorkerTest, BasicProperties) {
  ChemistryWorker worker;
  worker.setPropertyCount(10);
  EXPECT_EQ(worker.getPropertyCount(), 10);

  worker.setCellCount(500);
  EXPECT_EQ(worker.getCellCount(), 500);

  std::vector<int> validity = {1, 0, 1, 1, 0};
  worker.setAiValidityVector(validity);
  EXPECT_EQ(worker.getAiValidityVector(), validity);
}

TEST(WorkDispatcherTest, DispatchSingleRankNoWorkers) {
  WorkDispatcher dispatcher(50, MPI_COMM_SELF);
  Field field(4, {1.0, 2.0, 3.0, 4.0}, {"A"});
  auto timings = dispatcher.dispatch(field, 0.1, 1, 0.0);
  EXPECT_DOUBLE_EQ(timings.idle_time, 0.0);
  EXPECT_DOUBLE_EQ(timings.send_recv_time, 0.0);
}
