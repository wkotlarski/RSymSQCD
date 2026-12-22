#include "utils.hpp"
#include "mathematica_wrapper.hpp"

#include "nlohmann/json.hpp"
#include "spdlog/fmt/fmt.h"
#include "spdlog/spdlog.h"

#include <boost/math/special_functions/pow.hpp>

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

void print_to_terminal(
   std::string_view str,
   std::array<double, 3> const& tree, std::array<double, 3> const& virt, std::array<double, 3> const& soft, std:: array<double,3> const& hard)
{
   static constexpr std::string_view line = "-------------------------------------------------------------------\n";

   std::cout << "\nResults for subprocess " << str << '\n';
   std::cout << line;
   fmt::print("          Born (B): {: .5e} +/- {:.1e} fb\n", tree.at(0),
              tree.at(1));
   fmt::print("       Virtual (V): {: .5e} +/- {:.1e} fb\n", virt.at(0),
              virt.at(1));
   fmt::print("       Real (S+HC): {: .5e} +/- {:.1e} fb\n", soft.at(0),
              soft.at(1));
   fmt::print("        Real (HnC): {: .5e} +/- {:.1e} fb\n", hard.at(0),
              hard.at(1));
   std::cout << line;
   fmt::print("sum (B+V+S+HC+HnC): {: .5e} +/- {:.1e} fb\n",
              tree.at(0) + virt.at(0) + hard.at(0) + soft.at(0),
              std::sqrt(pow<2>(tree.at(1)) + pow<2>(virt.at(1)) +
                        pow<2>(hard.at(1)) + pow<2>(soft.at(1))));
   warn_if_unreliable(str, "Born", tree);
   warn_if_unreliable(str, "Virtual", virt);
   warn_if_unreliable(str, "S+HC", soft);
   warn_if_unreliable(str, "HnC", hard);
}

void print_to_terminal(std::string_view str, std::array<double, 3> const& tree) {
   std::cout << "\nResults for subprocess " << str << '\n';
   std::cout << std::scientific;
   //print out LO run statistics
   std::cout << "---------------------------------------------------------------\n";
   std::cout << std::setprecision(5);
   std::cout << std::setw(12) << "born:" << std::setw(13) << tree.at(0)
             << " +/- " << std::setprecision(1) << tree.at(1) << " fb\n";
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
