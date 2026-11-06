#include <gtest/gtest.h>

#include <IO/CommandLineParser.hpp>
#include <poet.hpp>

#include <Base/RInsidePOET.hpp>

#include <filesystem>
#include <fstream>
#include <vector>

using namespace poet;

TEST(CommandLineParserTest, HelpFlagReturnsHelp) {
  const char *argv[] = {"poet", "--help"};
  int argc = 2;

  RInsidePOET &R = RInsidePOET::getInstance();

  RuntimeParameters params;
  auto res =
      CommandLineParser::parse(argc, const_cast<char **>(argv), params, 0);

  EXPECT_EQ(res, CommandLineParser::ParseResult::HELP);
}

TEST(CommandLineParserTest, MissingRequiredArgumentsReturnsError) {
  const char *argv[] = {"poet"};
  int argc = 1;

  RInsidePOET &R = RInsidePOET::getInstance();

  RuntimeParameters params;
  auto res =
      CommandLineParser::parse(argc, const_cast<char **>(argv), params, 0);

  EXPECT_EQ(res, CommandLineParser::ParseResult::ERROR);
}

TEST(CommandLineParserTest, NonExistentInputFileReturnsError) {
  const char *argv[] = {"poet", "non_existent_runtime.R",
                        "non_existent_init.qs2", "/tmp/out"};
  int argc = 4;

  RInsidePOET &R = RInsidePOET::getInstance();

  RuntimeParameters params;
  auto res =
      CommandLineParser::parse(argc, const_cast<char **>(argv), params, 0);

  EXPECT_EQ(res, CommandLineParser::ParseResult::ERROR);
}

TEST(CommandLineParserTest, CompressionOptions) {
  RInsidePOET &R = RInsidePOET::getInstance();

  auto temp_dir = std::filesystem::temp_directory_path() / "poet_cli_test";
  std::filesystem::create_directories(temp_dir);
  auto dummy_rt = temp_dir / "dummy_rt.R";
  auto dummy_init = temp_dir / "dummy_init.h5";
  {
    std::ofstream ofs1(dummy_rt);
    ofs1 << "list(timesteps = c(0.0, 1.0), store_result = TRUE)\n";
    std::ofstream ofs2(dummy_init);
    ofs2 << "# dummy init";
  }

  std::string rt_str = dummy_rt.string();
  std::string init_str = dummy_init.string();
  std::string out_str = temp_dir.string();

  // Test default compression (deflate, level 3)
  {
    const char *argv[] = {"poet", rt_str.c_str(), init_str.c_str(), out_str.c_str()};
    RuntimeParameters params;
    auto res = CommandLineParser::parse(4, const_cast<char **>(argv), params, 0);
    EXPECT_EQ(res, CommandLineParser::ParseResult::OK);
    EXPECT_EQ(params.compression_type, CompressionType::DEFLATE);
    EXPECT_EQ(params.compression_level, 3u);
  }

  // Test --compression none
  {
    const char *argv[] = {"poet", "--compression", "none", rt_str.c_str(), init_str.c_str(), out_str.c_str()};
    RuntimeParameters params;
    auto res = CommandLineParser::parse(6, const_cast<char **>(argv), params, 0);
    EXPECT_EQ(res, CommandLineParser::ParseResult::OK);
    EXPECT_EQ(params.compression_type, CompressionType::NONE);
  }

  // Test --compression deflate --compression-level 5
  {
    const char *argv[] = {"poet", "--compression", "deflate", "--compression-level", "5",
                          rt_str.c_str(), init_str.c_str(), out_str.c_str()};
    RuntimeParameters params;
    auto res = CommandLineParser::parse(8, const_cast<char **>(argv), params, 0);
    EXPECT_EQ(res, CommandLineParser::ParseResult::OK);
    EXPECT_EQ(params.compression_type, CompressionType::DEFLATE);
    EXPECT_EQ(params.compression_level, 5u);
  }

#ifdef POET_HAVE_ZSTD
  // Test --compression zstd
  {
    const char *argv[] = {"poet", "--compression", "zstd", "--compression-level", "7",
                          rt_str.c_str(), init_str.c_str(), out_str.c_str()};
    RuntimeParameters params;
    auto res = CommandLineParser::parse(8, const_cast<char **>(argv), params, 0);
    EXPECT_EQ(res, CommandLineParser::ParseResult::OK);
    EXPECT_EQ(params.compression_type, CompressionType::ZSTD);
    EXPECT_EQ(params.compression_level, 7u);
  }
#endif

#ifdef POET_HAVE_BLOSC
  // Test --compression blosc
  {
    const char *argv[] = {"poet", "--compression", "blosc", "--compression-level", "4",
                          rt_str.c_str(), init_str.c_str(), out_str.c_str()};
    RuntimeParameters params;
    auto res = CommandLineParser::parse(8, const_cast<char **>(argv), params, 0);
    EXPECT_EQ(res, CommandLineParser::ParseResult::OK);
    EXPECT_EQ(params.compression_type, CompressionType::BLOSC);
    EXPECT_EQ(params.compression_level, 4u);
  }
#endif

  // Test invalid compression algorithm
  {
    const char *argv[] = {"poet", "--compression", "invalid_algo",
                          rt_str.c_str(), init_str.c_str(), out_str.c_str()};
    RuntimeParameters params;
    auto res = CommandLineParser::parse(6, const_cast<char **>(argv), params, 0);
    EXPECT_EQ(res, CommandLineParser::ParseResult::ERROR);
  }

  // Test invalid compression level (e.g. 50 > 19)
  {
    const char *argv[] = {"poet", "--compression-level", "50",
                          rt_str.c_str(), init_str.c_str(), out_str.c_str()};
    RuntimeParameters params;
    auto res = CommandLineParser::parse(6, const_cast<char **>(argv), params, 0);
    EXPECT_EQ(res, CommandLineParser::ParseResult::ERROR);
  }

  std::filesystem::remove_all(temp_dir);
}

TEST(CommandLineParserTest, StoreResultEvaluation) {
  RuntimeParameters p_all;
  p_all.store_result_mode = StoreResultMode::ALL_ITERATIONS;
  EXPECT_TRUE(p_all.shouldStoreIteration(0, 10));
  EXPECT_TRUE(p_all.shouldStoreIteration(1, 10));
  EXPECT_TRUE(p_all.shouldStoreIteration(10, 10));

  RuntimeParameters p_last;
  p_last.store_result_mode = StoreResultMode::LAST_ITERATION;
  EXPECT_FALSE(p_last.shouldStoreIteration(0, 10));
  EXPECT_FALSE(p_last.shouldStoreIteration(1, 10));
  EXPECT_TRUE(p_last.shouldStoreIteration(10, 10));

  RuntimeParameters p_sel;
  p_sel.store_result_mode = StoreResultMode::SELECTED_ITERATIONS;
  p_sel.store_result_iterations = {0, 5, 10};
  EXPECT_TRUE(p_sel.shouldStoreIteration(0, 10));
  EXPECT_FALSE(p_sel.shouldStoreIteration(1, 10));
  EXPECT_TRUE(p_sel.shouldStoreIteration(5, 10));
  EXPECT_FALSE(p_sel.shouldStoreIteration(6, 10));
  EXPECT_TRUE(p_sel.shouldStoreIteration(10, 10));
}
