#include "utils.hpp"
#include "mathematica_wrapper.hpp"

#include "nlohmann/json.hpp"
#include "spdlog/fmt/fmt.h"
#include "spdlog/spdlog.h"

#include <boost/math/special_functions/pow.hpp>

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <string_view>

using boost::math::pow;

namespace {

/// Cuba's chi^2 probability above which its error estimate is unreliable
constexpr double unreliable_chi2_prob = 0.95;

/// warns if Cuba reports an unreliable error estimate (the third entry of a
/// result is its chi^2 probability; 0 from deterministic integrations)
void warn_if_unreliable(std::string_view channel, std::string_view part,
                        std::array<double, 3> const &result) {
   if (result.at(2) > unreliable_chi2_prob) {
      if (auto console = spdlog::get("console")) {
         console->warn("{} of {}: chi^2 probability {:.3f} of the Cuba "
                       "integration, the error estimate may be unreliable",
                       part, channel, result.at(2));
      }
   }
}

} // namespace

std::string format_with_error(double value, double error) {
   int digits = 6;
   if (error > 0. && value != 0. && std::isfinite(value) &&
       std::isfinite(error)) {
      const int ev = static_cast<int>(std::floor(std::log10(std::abs(value))));
      const int ee = static_cast<int>(std::floor(std::log10(error)));
      digits = std::clamp(ev - ee + 2, 2, 16);
   }
   return fmt::format("{: .{}e} +/- {:.1e}", value, digits - 1, error);
}

void print_to_terminal(
   std::string_view str,
   std::array<double, 3> const& tree, std::array<double, 3> const& virt, std::array<double, 3> const& soft, std:: array<double,3> const& hard)
{
   static constexpr std::string_view line = "-------------------------------------------------------------------\n";

   fmt::print("\nResults for subprocess {}\n{}", str, line);
   fmt::print("          Born (B): {} fb\n",
              format_with_error(tree.at(0), tree.at(1)));
   fmt::print("       Virtual (V): {} fb\n",
              format_with_error(virt.at(0), virt.at(1)));
   fmt::print("       Real (S+HC): {} fb\n",
              format_with_error(soft.at(0), soft.at(1)));
   fmt::print("        Real (HnC): {} fb\n",
              format_with_error(hard.at(0), hard.at(1)));
   fmt::print("{}", line);
   fmt::print(
      "sum (B+V+S+HC+HnC): {} fb\n",
      format_with_error(tree.at(0) + virt.at(0) + hard.at(0) + soft.at(0),
                        std::sqrt(pow<2>(tree.at(1)) + pow<2>(virt.at(1)) +
                                  pow<2>(hard.at(1)) + pow<2>(soft.at(1)))));
   warn_if_unreliable(str, "Born", tree);
   warn_if_unreliable(str, "Virtual", virt);
   warn_if_unreliable(str, "S+HC", soft);
   warn_if_unreliable(str, "HnC", hard);
}

void print_to_terminal(std::string_view str, std::array<double, 3> const& tree) {
   fmt::print("\nResults for subprocess {}\n", str);
   fmt::print(
      "---------------------------------------------------------------\n");
   fmt::print("       born: {} fb\n",
              format_with_error(tree.at(0), tree.at(1)));
   warn_if_unreliable(str, "Born", tree);
}

void xsec_to_json(nlohmann::json& j, std::string const& str, std::array<double, 3> const& tree) {
   j["cross sections"][str] = {
      {"tree", {{"res", tree.at(0)}, {"err", tree.at(1)}}}};
}

void xsec_to_json(
      nlohmann::json& j,
      std::string const& str,
      std::array<double, 3> const& tree, std::array<double, 3> const& virt, std::array<double, 3> const& soft, std::array<double, 3> const& hard) {

   // chi2_prob: Vegas' chi^2 probability of the hard part (the largest over
   // the channels of diagram subtraction); close to 1: unreliable error
   j["cross sections"][str] = {
      {"tree", {{"res", tree.at(0)}, {"err", tree.at(1)}}},
      {"virtual", {{"res", virt.at(0)}, {"err", virt.at(1)}}},
      {"SC", {{"res", soft.at(0)}, {"err", soft.at(1)}}},
      {"HnonC",
       {{"res", hard.at(0)}, {"err", hard.at(1)}, {"chi2_prob", hard.at(2)}}}};
}


void print_to_terminal(ChannelResult const& c) {
   if (c.v || c.s || c.h) {
      print_to_terminal(c.channel_name, c.b, c.v.value_or(std::array<double, 3>{0., 0., 0.}), c.s.value_or(std::array<double, 3>{0., 0., 0.}), c.h.value_or(std::array<double, 3>{0., 0., 0.}));
   }
   else {
      print_to_terminal(c.channel_name, c.b);
   }
}

void xsec_to_json(
      nlohmann::json& j,
      ChannelResult const& c) {
   if (c.v || c.s || c.h) {
      xsec_to_json(j, c.channel_name, c.b, c.v.value_or(std::array<double, 3>{0., 0., 0.}), c.s.value_or(std::array<double, 3>{0., 0., 0.}), c.h.value_or(std::array<double, 3>{0., 0., 0.}));
   }
   else {
      xsec_to_json(j, c.channel_name, c.b);
   }
}

Totals totals(std::vector<ChannelResult> const &channels, bool nlo) {
   std::array<double, 3> b{}, all{};
   for (ChannelResult const &c : channels) {
      b += c.b;
      all += c.b;
      for (auto const &part : {c.v, c.s, c.h}) {
         all += part.value_or(std::array<double, 3>{0., 0., 0.});
      }
   }
   Totals t;
   t.lo = {b.at(0), b.at(1)};
   if (nlo) {
      t.nlo = {all.at(0), all.at(1)};
      if (b.at(0) != 0.) {
         // K - 1 = corrections/LO, with the corrections independent of LO
         const double corr = all.at(0) - b.at(0);
         const double corr_err =
            std::sqrt(std::max(0., pow<2>(all.at(1)) - pow<2>(b.at(1))));
         t.k = {
            all.at(0) / b.at(0),
            std::hypot(corr_err / b.at(0), corr * b.at(1) / pow<2>(b.at(0)))};
      }
   }
   return t;
}

void print_to_terminal(Totals const &t) {
   fmt::print("\nTotal cross section\n");
   fmt::print(
      "---------------------------------------------------------------\n");
   fmt::print("         LO: {} fb\n",
              format_with_error(t.lo.at(0), t.lo.at(1)));
   if (t.nlo) {
      fmt::print("        NLO: {} fb\n",
                 format_with_error(t.nlo->at(0), t.nlo->at(1)));
   }
   if (t.k) {
      fmt::print("     NLO/LO: {}\n",
                 format_with_error(t.k->at(0), t.k->at(1)));
   }
}

void totals_to_json(nlohmann::json &j, Totals const &t) {
   j["totals"]["LO"] = {{"res", t.lo.at(0)}, {"err", t.lo.at(1)}};
   if (t.nlo) {
      j["totals"]["NLO"] = {{"res", t.nlo->at(0)}, {"err", t.nlo->at(1)}};
   }
   if (t.k) {
      j["totals"]["K"] = {{"res", t.k->at(0)}, {"err", t.k->at(1)}};
   }
}
