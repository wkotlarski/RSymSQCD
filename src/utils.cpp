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
#include <string>
#include <string_view>
#include <vector>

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

/// number of digits of the value that the error resolves (up to two
/// significant digits of the error); 6 if the error is 0
int resolved_digits(double value, double error) {
   int digits = 6;
   if (error > 0. && value != 0. && std::isfinite(value) &&
       std::isfinite(error)) {
      const int ev = static_cast<int>(std::floor(std::log10(std::abs(value))));
      const int ee = static_cast<int>(std::floor(std::log10(error)));
      digits = std::clamp(ev - ee + 2, 2, 16);
   }
   return digits;
}

/// names of the parts of the NLO corrections
struct PartLabels {
   std::string_view virt, collinear, real;
};
constexpr PartLabels labels(IRMethod method) {
   return method == IRMethod::Slicing
             // soft + hard-collinear, with the PDF counterterms, and the rest
             // of the real emission
             ? PartLabels{"Virtual", "Soft + collinear", "Hard, non-collinear"}
             : PartLabels{"Virtual + I", "K + P", "Real - dipoles"};
}

/// one line "label: value ± error" of a block of results
struct Row {
   std::string_view label;
   double value, error;
};

/// prints the title and the rows below a separator as wide as the widest row,
/// with aligned columns; all values get the digits of the most precise one, so
/// that they are equally wide. A second separator goes before the last row if
/// it is the sum of the others
void print_block(std::string_view title, std::vector<Row> const &rows,
                 bool last_is_sum = false) {
   int digits = 0;
   std::size_t label_width = 0;
   for (Row const &r : rows) {
      digits = std::max(digits, resolved_digits(r.value, r.error));
      label_width = std::max(label_width, r.label.size());
   }
   std::vector<std::string> lines;
   std::size_t width = 0;
   for (Row const &r : rows) {
      lines.push_back(fmt::format("{:>{}}: {: .{}e} ± {:.1e}", r.label,
                                  label_width, r.value, digits - 1, r.error));
      // ± is one column wide but two bytes long
      width = std::max(width, lines.back().size() - 1);
   }
   const std::string separator(width, '-');
   fmt::print("\n{}\n{}\n", title, separator);
   for (std::size_t i = 0; i < lines.size(); ++i) {
      if (last_is_sum && i + 1 == lines.size()) {
         fmt::print("{}\n", separator);
      }
      fmt::print("{}\n", lines[i]);
   }
}

} // namespace

void print_to_terminal(std::string const &title, std::string_view str,
                       std::array<double, 3> const &tree,
                       std::array<double, 3> const &virt,
                       std::array<double, 3> const &soft,
                       std::array<double, 3> const &hard, IRMethod method) {
   const PartLabels part = labels(method);
   print_block(title,
               {{"Born", tree.at(0), tree.at(1)},
                {part.virt, virt.at(0), virt.at(1)},
                {part.collinear, soft.at(0), soft.at(1)},
                {part.real, hard.at(0), hard.at(1)},
                {"Sum", tree.at(0) + virt.at(0) + hard.at(0) + soft.at(0),
                 std::sqrt(pow<2>(tree.at(1)) + pow<2>(virt.at(1)) +
                           pow<2>(hard.at(1)) + pow<2>(soft.at(1)))}},
               true);
   warn_if_unreliable(str, "Born", tree);
   warn_if_unreliable(str, part.virt, virt);
   warn_if_unreliable(str, part.collinear, soft);
   warn_if_unreliable(str, part.real, hard);
}

void print_to_terminal(std::string const &title, std::string_view str,
                       std::array<double, 3> const &tree) {
   print_block(title, {{"Born", tree.at(0), tree.at(1)}});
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

namespace {

void print_with_title(std::string const &title, ChannelResult const &c) {
   constexpr std::array<double, 3> zero{0., 0., 0.};
   if (c.v || c.s || c.h) {
      print_to_terminal(title, c.channel_name, c.b, c.v.value_or(zero),
                        c.s.value_or(zero), c.h.value_or(zero), c.ir_method);
   } else {
      print_to_terminal(title, c.channel_name, c.b);
   }
}

} // namespace

void print_to_terminal(ChannelResult const &c) {
   print_with_title(
      fmt::format("Results for subprocess {} [fb]", c.channel_name), c);
}

void print_sum_to_terminal(ChannelResult const &sum) {
   print_with_title("Sum over subprocesses [fb]", sum);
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
   std::vector<Row> rows{{"LO", t.lo.at(0), t.lo.at(1)}};
   if (t.nlo) {
      rows.push_back({"NLO", t.nlo->at(0), t.nlo->at(1)});
   }
   if (t.k) {
      rows.push_back({"NLO/LO", t.k->at(0), t.k->at(1)});
   }
   print_block("Total cross section [fb]", rows);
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
