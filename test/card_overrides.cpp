#include "card.hpp"

#include <boost/property_tree/ini_parser.hpp>
#include <boost/property_tree/ptree.hpp>
#include <gtest/gtest.h>

#include <cmath>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

boost::property_tree::ptree make_card() {
   std::istringstream ini("[collider]\nsqrt_s = 13e+3\npdf = "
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
   const auto o = parse_card_override("  my section . sqrt_s = 13.6e3 ");
   EXPECT_EQ(o.key, "my section.sqrt_s");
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
      apply_card_overrides(pt, {"collider.sqrt_s=13.6e3", "masses.gluino=2000",
                                "masses.gluino=2500"});
   ASSERT_EQ(applied.size(), 3u);
   for (auto const &o : applied) {
      EXPECT_FALSE(o.added) << o.key;
   }
   EXPECT_DOUBLE_EQ(pt.get<double>("collider.sqrt_s"), 13.6e3);
   EXPECT_DOUBLE_EQ(pt.get<double>("masses.gluino"), 2500.);
   EXPECT_EQ(pt.get<std::string>("collider.pdf"), "MMHT2014lo68cl");
}

TEST(CardOverrides, ReportsAndAddsNewEntries) {
   auto pt = make_card();
   const auto applied = apply_card_overrides(
      pt, {"masses.squarks=1800", "technical.delta_s=1e-4"});
   ASSERT_EQ(applied.size(), 2u);
   EXPECT_TRUE(applied[0].added);
   EXPECT_EQ(applied[1].key, "technical.delta_s");
   EXPECT_TRUE(applied[1].added);
   EXPECT_DOUBLE_EQ(pt.get<double>("masses.squarks"), 1800.);
   EXPECT_DOUBLE_EQ(pt.get<double>("technical.delta_s"), 1e-4);
}

TEST(CardOverrides, MalformedOverrideLeavesCardUnchanged) {
   auto pt = make_card();
   EXPECT_THROW(apply_card_overrides(pt, {"masses.gluino=2500", "bad"}),
                std::invalid_argument);
   EXPECT_DOUBLE_EQ(pt.get<double>("masses.gluino"), 1500.);
}

// read_run_card
// ---------------------------------------------------------------------------

namespace {

boost::property_tree::ptree parse(std::string const &text) {
   std::istringstream ini(text);
   boost::property_tree::ptree pt;
   boost::property_tree::ini_parser::read_ini(ini, pt);
   return pt;
}

const std::string mrssm_card =
   "[collider]\nsqrt_s = 13e3\npdf = MMHT2014nlo68cl\n"
   "mu_r = 1500\nmu_f = 1500\n"
   "[process]\nmodel = MRSSM\nprocess = pp_suLsuR\norder = NLO\n"
   "[masses]\nsquarks = 1500\ngluino = 2000\n"
   "pseudoscalar_sgluon = 5000\ntop = 172\n";

/// the message of the std::invalid_argument read_run_card throws, or "" if
/// it doesn't
std::string error_of(std::string const &text) {
   try {
      read_run_card(parse(text));
   } catch (std::invalid_argument const &e) {
      return e.what();
   }
   return "";
}

} // anonymous namespace

TEST(RunCard, ReadsValuesAndDefaults) {
   const auto c = read_run_card(parse(mrssm_card));
   EXPECT_DOUBLE_EQ(c.sqrt_s, 13e3);
   EXPECT_EQ(c.pdf, "MMHT2014nlo68cl");
   EXPECT_EQ(c.model, "MRSSM");
   EXPECT_EQ(c.order, "NLO");
   EXPECT_DOUBLE_EQ(c.pseudoscalar_sgluon.value(), 5000.);
   EXPECT_FALSE(c.sgluon);
   EXPECT_DOUBLE_EQ(c.delta_s, 1e-5);
   EXPECT_DOUBLE_EQ(c.delta_c, 1e-6);
   EXPECT_EQ(c.scheme, Scheme::DS);
   EXPECT_DOUBLE_EQ(c.signed_width_over_mass(), 1e-3);
   EXPECT_EQ(c.eta_sign, -1);
   EXPECT_DOUBLE_EQ(c.delta, 0.);
}

TEST(RunCard, ReadsInfraredMethod) {
   const std::string card =
      "[collider]\nsqrt_s = 13e3\npdf = MMHT2014nlo68cl\nmu_r = 1e3\n"
      "mu_f = 1e3\n[process]\nmodel = Sgluons\nprocess = pp_OO\n"
      "order = NLO\n[masses]\nsgluon = 1e3\ntop = 172\n";
   const std::string dipoles = "[technical]\nir_method = dipoles\n";
   EXPECT_EQ(read_run_card(parse(card)).ir_method, IRMethod::Slicing);
   EXPECT_EQ(read_run_card(parse(card + dipoles)).ir_method, IRMethod::Dipoles);
   EXPECT_NE(error_of(card + "[technical]\nir_method = FKS\n").find("FKS"),
             std::string::npos);
}

TEST(RunCard, ReadsDiagramSubtraction) {
   const auto c = read_run_card(
      parse(mrssm_card +
            "[technical]\ndelta_s = 1e-4\nscheme = DS\nwidth_over_mass = 1e-2\n"
            "[developer]\neta_sign = 1\n"));
   EXPECT_DOUBLE_EQ(c.delta_s, 1e-4);
   EXPECT_EQ(c.scheme, Scheme::DS);
   EXPECT_DOUBLE_EQ(c.signed_width_over_mass(), 1e-2);
   EXPECT_EQ(c.eta_sign, 1);
}

TEST(RunCard, ReadsDiagramRemoval) {
   const auto c =
      read_run_card(parse(mrssm_card + "[technical]\nscheme = DR\n"));
   EXPECT_EQ(c.scheme, Scheme::DR);
   EXPECT_DOUBLE_EQ(c.width_over_mass, 0.);
   EXPECT_DOUBLE_EQ(c.signed_width_over_mass(), -1.);
}

TEST(RunCard, RejectsTheOldFormatWithAHint) {
   EXPECT_NE(
      error_of("[collider setup]\nsqrt_S = 13e3\n").find("convert_run_card.py"),
      std::string::npos);
}

TEST(RunCard, ReportsAllProblems) {
   const auto e =
      error_of("[collider]\nsqrt_s = abc\npdf = X\nmu_r = -1\n"
               "[process]\nmodel = MRSSM\nprocess = pp_suLsuR\norder = NNLO\n"
               "[masses]\nsquarks = 1500\ngluino = 2000\ntop = 172\nsgluon = "
               "1000\nstop = 1\n"
               "[technical]\nscheme = XX\n[extra]\nx = 1\n");
   for (std::string const problem :
        {"collider.sqrt_s = abc isn't a number",
         "collider.mu_r must be positive", "missing collider.mu_f",
         "process.order = NNLO", "missing masses.pseudoscalar_sgluon",
         "masses.sgluon isn't a parameter of the MRSSM",
         "unknown key masses.stop", "technical.scheme = XX: DR or DS",
         "unknown section [extra]"}) {
      EXPECT_NE(e.find(problem), std::string::npos) << problem << " in\n" << e;
   }
}

TEST(RunCard, RejectsWidthWithDiagramRemovalAndBadDeveloperValues) {
   const auto e =
      error_of(mrssm_card + "[technical]\nscheme = DR\nwidth_over_mass = 1e-2\n"
                            "[developer]\neta_sign = 2\n");
   EXPECT_NE(e.find("width_over_mass is only for scheme = DS"),
             std::string::npos)
      << e;
   EXPECT_NE(e.find("eta_sign must be -1 or 1"), std::string::npos) << e;
}

TEST(RunCard, RejectsLargeCutsAndIntegers) {
   const auto e = error_of(mrssm_card + "[technical]\ndelta_s = 1\ndelta_c = "
                                        "3\n[developer]\neta_sign = 1e12\n");
   for (std::string const problem :
        {"delta_s must be below 1", "delta_c must be below 1",
         "eta_sign must be an integer"}) {
      EXPECT_NE(e.find(problem), std::string::npos) << problem << " in\n" << e;
   }
}

TEST(RunCard, LoopLibrary) {
   EXPECT_FALSE(read_run_card(parse(mrssm_card)).loop_library.has_value());
   const auto c = read_run_card(
      parse(mrssm_card + "[technical]\nloop_library = Collier\n"));
   EXPECT_EQ(c.loop_library, "Collier");
   EXPECT_NE(error_of(mrssm_card + "[technical]\nloop_library = QCDLoop\n")
                .find("LoopTools or Collier"),
             std::string::npos);
}

TEST(RunCard, SquarkFlavoursOnlyInTheMSSM) {
   std::string card = mrssm_card;
   card.insert(card.find("order = NLO\n"), "squark_flavours = 4\n");
   EXPECT_NE(error_of(card).find("only for the MSSM"), std::string::npos);
   const auto c = read_run_card(
      parse("[collider]\nsqrt_s = 13e3\npdf = X\nmu_r = 1\nmu_f = 1\n"
            "[process]\nmodel = MSSM\nprocess = pp_sqsq+cc\norder = "
            "LO\nsquark_flavours = 4\n"
            "[masses]\nsquarks = 1500\ngluino = 2000\ntop = 172\n"));
   EXPECT_EQ(c.squark_flavours, 4);
}

TEST(ScaleFactors, NumberOfPoints) {
   EXPECT_EQ(parse_scale_factors("1"), std::vector<double>{1.});
   EXPECT_EQ(parse_scale_factors(" 3 "), (std::vector<double>{0.5, 1., 2.}));
   const auto five = parse_scale_factors("5");
   ASSERT_EQ(five.size(), 5u);
   EXPECT_DOUBLE_EQ(five[1], std::sqrt(0.5));
   EXPECT_EQ(five[2], 1.);
   EXPECT_DOUBLE_EQ(five[3], std::sqrt(2.));
}

TEST(ScaleFactors, List) {
   const std::vector<double> three{0.5, 1., 2.};
   for (const std::string list :
        {"1/2, 1, 2", "[1/2, 1, 2]", "2,0.5", "[2, 1/2, 2, 1]"}) {
      EXPECT_EQ(parse_scale_factors(list), three) << list;
   }
   EXPECT_EQ(parse_scale_factors("1/4"), (std::vector<double>{0.25, 1.}));
   EXPECT_EQ(parse_scale_factors("[2]"), (std::vector<double>{1., 2.}));
}

TEST(ScaleFactors, RejectsMalformedValues) {
   for (const std::string value :
        {"2", "0", "-3", "2.5", "101", "yes", "", "[1/2, 2", "[]", "1/2,,2",
         "1/2, 2,", "0, 1", "-1, 2", "1/0, 1", "1/2/3", "1, x"}) {
      EXPECT_THROW(parse_scale_factors(value), std::invalid_argument) << value;
   }
}

TEST(ScaleFactors, InTheRunCard) {
   const auto none = read_run_card(parse(mrssm_card));
   EXPECT_EQ(none.mu_r_factors, std::vector<double>{1.});
   EXPECT_EQ(none.mu_f_factors, std::vector<double>{1.});
   const std::string card = mrssm_card;
   const auto c = read_run_card(
      parse(card + "\n[uncertainties]\nmu_r = 3\nmu_f = [1/2, 4]\n"));
   EXPECT_EQ(c.mu_r_factors, (std::vector<double>{0.5, 1., 2.}));
   EXPECT_EQ(c.mu_f_factors, (std::vector<double>{0.5, 1., 4.}));
   EXPECT_FALSE(read_run_card(parse(card + "\n[uncertainties]\nmu_r = 3\n"))
                   .pdf_uncertainty);
   EXPECT_TRUE(read_run_card(parse(card + "\n[uncertainties]\npdf = yes\n"))
                  .pdf_uncertainty);
   EXPECT_NE(error_of(card + "\n[uncertainties]\npdf = 3\n")
                .find("uncertainties.pdf must be yes or no"),
             std::string::npos);
   EXPECT_NE(error_of(card + "\n[uncertainties]\nmu_r = 4\n")
                .find("uncertainties.mu_r = 4"),
             std::string::npos);
}

TEST(PartValues, Parse) {
   const PartValues defaults{6, 4, 6, 4};
   auto parse_parts = [&](std::vector<std::string> const &args, int min = 1) {
      const auto v = parse_part_values(args, defaults, min);
      return std::vector<int>{v.born, v.virt, v.sc, v.hard};
   };
   EXPECT_EQ(parse_parts({}), (std::vector<int>{6, 4, 6, 4}));
   EXPECT_EQ(parse_parts({"hard=5"}), (std::vector<int>{6, 4, 6, 5}));
   EXPECT_EQ(parse_parts({"virt=3, hard = 5", "hard=2"}),
             (std::vector<int>{6, 3, 6, 2}));
   EXPECT_EQ(parse_parts({"born=0"}, 0), (std::vector<int>{0, 4, 6, 4}));
   for (const char *bad : {"", "5", "hard", "hard=", "hard=0", "hard=5.5",
                           "hard=x", "real=5", "hard=5,", "hard=5;virt=3"}) {
      EXPECT_THROW(parse_parts({bad}), std::invalid_argument) << bad;
   }
}
