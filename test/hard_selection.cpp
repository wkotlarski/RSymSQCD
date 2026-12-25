#include "nlo_channel.hpp"

#include "gtest/gtest.h"

#include <stdexcept>

namespace {

using Momenta = DiagramSubtraction::Momenta;

struct Model {
   double all(double, Momenta const &) const { return 1.; }
   double dr(double, Momenta const &) const { return 2.; }
   double ds(double, Momenta const &) const { return 3.; }
   double res35(double, Momenta const &) const { return 4.; }
};

const HardMEs<Model> mes{&Model::all, &Model::dr, &Model::ds, &Model::res35};

/// the chosen matrix element (1: all diagrams, 2: DR, 3: DS)
double chosen(HardMEs<Model> const &h, Resonance const &res) {
   const Model model;
   const auto [f, subtraction] = select_hard(model, h, res);
   EXPECT_EQ(subtraction.has_value(), f == &Model::ds);
   return (model.*f)(0.1, Momenta{});
}

} // anonymous namespace

TEST(HardSelection, DiagramRemoval) {
   EXPECT_EQ(chosen(mes, {1499., -1., 1500.}), 1.);
   // equal masses: as for a resonance that can be on shell
   EXPECT_EQ(chosen(mes, {1500., -1., 1500.}), 2.);
   EXPECT_EQ(chosen(mes, {1501., -1., 1500.}), 2.);
}

TEST(HardSelection, DiagramSubtraction) {
   EXPECT_EQ(chosen(mes, {1499., 1., 1500.}), 1.);
   EXPECT_EQ(chosen(mes, {1500., 1., 1500.}), 1.);
   EXPECT_EQ(chosen(mes, {1501., 1., 1500.}), 3.);
}

TEST(HardSelection, WithoutResonanceOrDR) {
   EXPECT_EQ(chosen({&Model::all}, {1501., -1., 1500.}), 1.);
   const HardMEs<Model> no_dr{&Model::all, nullptr, &Model::ds, &Model::res35};
   EXPECT_EQ(chosen(no_dr, {1500., -1., 1500.}), 1.);
   EXPECT_THROW(chosen(no_dr, {1501., -1., 1500.}), std::runtime_error);
}
