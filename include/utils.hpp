#ifndef UTILS_H_
#define UTILS_H_

#include "ir_method.hpp"

#include <nlohmann/json_fwd.hpp>

#include <array>
#include <cmath>
#include <optional>
#include <string>
#include <vector>

/// The parts of the cross section. With dipoles v, s and h are the virtual
/// corrections + I, K + P and the real emission - dipoles
struct ChannelResult {
   std::string channel_name;
   std::array<double, 3> b {0., 0., 0.};
   std::optional<std::array<double, 3>> v;
   std::optional<std::array<double, 3>> s;
   std::optional<std::array<double, 3>> h;
   IRMethod ir_method = IRMethod::Slicing;
   /// for the PDF tables after the first (XSectionParameters::pdf_tables): the
   /// Born and the sum of the other parts, in fb
   std::vector<double> b_variations, corrections_variations;
};

void print_to_terminal(ChannelResult const&);
/// the parts summed over the subprocesses
void print_sum_to_terminal(ChannelResult const &sum);
void xsec_to_json(nlohmann::json&, ChannelResult const&);

/// sums over the channels: LO (Born), NLO (Born + virtual + S+HC + hard) and
/// K = NLO/LO, {value, error}; errors added in quadrature
struct Totals {
   std::array<double, 2> lo{0., 0.};
   std::optional<std::array<double, 2>> nlo;
   std::optional<std::array<double, 2>> k;
};
Totals totals(std::vector<ChannelResult> const &, bool nlo);
void print_to_terminal(Totals const &);
void totals_to_json(nlohmann::json &, Totals const &);

inline std::array<double, 3> operator+(std::array<double, 3> const& x, std::array<double, 3> const& y) {
   return {x.at(0) + y.at(0), std::hypot(x.at(1), y.at(1)), std::max(x.at(2), y.at(2))};
}

inline std::array<double, 3>& operator+=(std::array<double, 3>& x, std::array<double, 3> const& y) {
   x.at(0) += y.at(0);
   x.at(1) = std::hypot(x.at(1), y.at(1));
   x.at(2) = std::max(x.at(2), y.at(2));
   return x;
}

#endif // UTILS_H_
