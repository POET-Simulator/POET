#include <gtest/gtest.h>

#include <IO/CommandLineParser.hpp>
#include <poet.hpp>

#include <Base/RInsidePOET.hpp>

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
