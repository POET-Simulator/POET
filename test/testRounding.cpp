#include <gtest/gtest.h>

#include <Chemistry/SurrogateModels/Rounding.hpp>

TEST(RoundingTest, ExpPosSigPos) {
  constexpr int signif = 3;
  poet::DHT_Rounder rounder;

  double input = 1.2345;
  auto rounded = rounder.round(input, signif, false);
  EXPECT_EQ(rounded.sc_notation.significant, 123);
  EXPECT_EQ(rounded.sc_notation.exp, 0);
}

TEST(RoundingTest, ExpPosSigNeg) {
  constexpr int signif = 3;
  poet::DHT_Rounder rounder;

  double input = -1.2345;
  auto rounded = rounder.round(input, signif, false);
  EXPECT_EQ(rounded.sc_notation.significant, -123);
  EXPECT_EQ(rounded.sc_notation.exp, 0);
}

TEST(RoundingTest, ExpNegSigPos) {
  constexpr int signif = 3;
  poet::DHT_Rounder rounder;

  double input = 1.23456789E-5;
  auto rounded = rounder.round(input, signif, false);
  EXPECT_EQ(rounded.sc_notation.significant, 123);
  EXPECT_EQ(rounded.sc_notation.exp, -5);
}

TEST(RoundingTest, ExpNegSigNeg) {
  constexpr int signif = 3;
  poet::DHT_Rounder rounder;

  double input = -1.23456789E-5;
  auto rounded = rounder.round(input, signif, false);
  EXPECT_EQ(rounded.sc_notation.significant, -123);
  EXPECT_EQ(rounded.sc_notation.exp, -5);
}

TEST(RoundingTest, ExceedingAqueousMinimumPos) {
  constexpr int signif = 3;
  poet::DHT_Rounder rounder;

  double input = 1.23456789E-14;
  auto rounded = rounder.round(input, signif, false);
  EXPECT_EQ(rounded.sc_notation.significant, 0);
  EXPECT_EQ(rounded.sc_notation.exp, 0);
}

TEST(RoundingTest, ExceedingAqueousMinimumNeg) {
  constexpr int signif = 3;
  poet::DHT_Rounder rounder;

  double input = -1.23456789E-14;
  auto rounded = rounder.round(input, signif, false);
  EXPECT_EQ(rounded.sc_notation.significant, 0);
  EXPECT_EQ(rounded.sc_notation.exp, 0);
}

TEST(RoundingTest, DiffExceedsAqueousMinimumPos) {
  constexpr int signif = 3;
  poet::DHT_Rounder rounder;

  double input = 1.23456789E-13;
  auto rounded = rounder.round(input, signif, false);
  EXPECT_EQ(rounded.sc_notation.significant, 1);
  EXPECT_EQ(rounded.sc_notation.exp, -13);
}

TEST(RoundingTest, DiffExceedsAqueousMinimumNeg) {
  constexpr int signif = 3;
  poet::DHT_Rounder rounder;

  double input = -1.23456789E-13;
  auto rounded = rounder.round(input, signif, false);
  EXPECT_EQ(rounded.sc_notation.significant, -1);
  EXPECT_EQ(rounded.sc_notation.exp, -13);
}

TEST(RoundingTest, DiffExceedsAqueousMinimumHandO_Pos) {
  constexpr int signif = 3;
  poet::DHT_Rounder rounder;

  double input = 1.23456789E-13;
  auto rounded = rounder.round(input, signif, true);
  EXPECT_EQ(rounded.sc_notation.significant, 123);
  EXPECT_EQ(rounded.sc_notation.exp, -13);
}

TEST(RoundingTest, DiffExceedsAqueousMinimumHandO_Neg) {
  constexpr int signif = 3;
  poet::DHT_Rounder rounder;

  double input = -1.23456789E-13;
  auto rounded = rounder.round(input, signif, true);
  EXPECT_EQ(rounded.sc_notation.significant, -123);
  EXPECT_EQ(rounded.sc_notation.exp, -13);
}
