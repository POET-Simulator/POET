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
