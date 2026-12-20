#include "card.hpp"

#include <boost/property_tree/ini_parser.hpp>
#include <boost/property_tree/ptree.hpp>
#include <gtest/gtest.h>

#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

boost::property_tree::ptree make_card() {
   std::istringstream ini("[collider setup]\nsqrt_S = 13e+3\npdf = "
                          "MMHT2014lo68cl\n[masses]\ngluino = 1500\n");
   boost::property_tree::ptree pt;
   boost::property_tree::ini_parser::read_ini(ini, pt);
   return pt;
}

} // anonymous namespace

TEST(CardOverrides, ParsesKeyAndValue) {
   const auto o = parse_card_override("masses.gluino=2500");
   EXPECT_EQ(o.key, "masses.gluino");
   EXPECT_EQ(o.value, "2500");
}

TEST(CardOverrides, TrimsSpacesButKeepsThemInsideNames) {
   const auto o = parse_card_override("  collider setup . sqrt_S = 13.6e3 ");
   EXPECT_EQ(o.key, "collider setup.sqrt_S");
   EXPECT_EQ(o.value, "13.6e3");
}

TEST(CardOverrides, ValueMayContainEqualsSign) {
   EXPECT_EQ(parse_card_override("process.process=a=b").value, "a=b");
}

TEST(CardOverrides, RejectsMalformedOverrides) {
   for (const std::string arg :
        {"masses.gluino", "masses=1", ".gluino=1", "masses.=1", "a.b.c=1",
         "masses.gluino=", "masses.gluino=  ", "=1"}) {
      EXPECT_THROW(parse_card_override(arg), std::invalid_argument) << arg;
   }
}

TEST(CardOverrides, OverridesExistingEntriesInOrder) {
   auto pt = make_card();
   const auto applied =
      apply_card_overrides(pt, {"collider setup.sqrt_S=13.6e3",
                                "masses.gluino=2000", "masses.gluino=2500"});
   ASSERT_EQ(applied.size(), 3u);
   for (auto const &o : applied) {
      EXPECT_FALSE(o.added) << o.key;
   }
   EXPECT_DOUBLE_EQ(pt.get<double>("collider setup.sqrt_S"), 13.6e3);
   EXPECT_DOUBLE_EQ(pt.get<double>("masses.gluino"), 2500.);
   EXPECT_EQ(pt.get<std::string>("collider setup.pdf"), "MMHT2014lo68cl");
}

TEST(CardOverrides, ReportsAndAddsNewEntries) {
   auto pt = make_card();
   const auto applied = apply_card_overrides(
      pt, {"masses.squarks=1800", "technical parameters.dS=1e-4"});
   ASSERT_EQ(applied.size(), 2u);
   EXPECT_TRUE(applied[0].added);
   EXPECT_EQ(applied[1].key, "technical parameters.dS");
   EXPECT_TRUE(applied[1].added);
   EXPECT_DOUBLE_EQ(pt.get<double>("masses.squarks"), 1800.);
   EXPECT_DOUBLE_EQ(pt.get<double>("technical parameters.dS"), 1e-4);
}

TEST(CardOverrides, MalformedOverrideLeavesCardUnchanged) {
   auto pt = make_card();
   EXPECT_THROW(apply_card_overrides(pt, {"masses.gluino=2500", "bad"}),
                std::invalid_argument);
   EXPECT_DOUBLE_EQ(pt.get<double>("masses.gluino"), 1500.);
}
