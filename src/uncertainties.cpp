#include "uncertainties.hpp"
#include "constants.hpp"

#include "spdlog/fmt/fmt.h"
#include <nlohmann/json.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <functional>
#include <string>
#include <utility>
#include <vector>

namespace {

std::size_t central_index(std::vector<double> const &factors) {
   return std::find(factors.begin(), factors.end(), 1.) - factors.begin();
}

/// muR, muF or both: what is varied, for the output
struct Variation {
   const char *label, *key;
   bool r, f;
};

std::vector<Variation> variations(ScaleVariation const &s) {
   const bool r = s.mu_r_factors.size() > 1, f = s.mu_f_factors.size() > 1;
   std::vector<Variation> result;
   if (r) {
      result.push_back({"muR", "mu_r", true, false});
   }
   if (f) {
      result.push_back({"muF", "mu_f", false, true});
   }
   if (r && f) {
      result.push_back({"muR and muF", "mu_r and mu_f", true, true});
   }
   return result;
}

} // namespace

ScaleVariation scale_variation(std::vector<ChannelResult> const &channels,
                               bool nlo, std::vector<double> mu_r_factors,
                               std::vector<double> mu_f_factors,
                               std::function<double(double)> const &alphas) {
   ScaleVariation result{
      std::move(mu_r_factors), std::move(mu_f_factors), {}, {}};
   auto const &rs = result.mu_r_factors;
   auto const &fs = result.mu_f_factors;

   // Born and corrections (virtual, S+HC, hard) at the central muR
   const std::size_t central = central_index(fs);
   std::vector<double> born(fs.size(), 0.), corrections(fs.size(), 0.);
   for (ChannelResult const &c : channels) {
      born[central] += c.b[0];
      for (auto const &part : {c.v, c.s, c.h}) {
         corrections[central] += part ? (*part)[0] : 0.;
      }
      for (std::size_t j = 0, k = 0; j < fs.size(); ++j) {
         if (j != central) {
            born[j] += c.b_variations.at(k);
            corrections[j] += c.corrections_variations.at(k);
            ++k;
         }
      }
   }

   constexpr double beta0 = 11. - 2. / 3. * 5.; // 5 flavours
   const double alphas_central = alphas(1.);
   if (nlo) {
      result.nlo.emplace();
   }
   for (double r : rs) {
      const double k = alphas(r) / alphas_central;
      const double log_term =
         alphas_central / two_pi * beta0 * 2. * std::log(r);
      auto &lo = result.lo.emplace_back();
      for (double b : born) {
         lo.push_back(k * k * b);
      }
      if (nlo) {
         auto &row = result.nlo->emplace_back();
         for (std::size_t j = 0; j < fs.size(); ++j) {
            row.push_back(k * k * born[j] +
                          k * k * k * (corrections[j] + log_term * born[j]));
         }
      }
   }
   return result;
}

Envelope envelope(ScaleVariation const &s, bool nlo, bool vary_r, bool vary_f) {
   auto const &sigma = nlo ? s.nlo.value() : s.lo;
   const std::size_t i0 = central_index(s.mu_r_factors),
                     j0 = central_index(s.mu_f_factors);
   const double central = sigma[i0][j0];
   Envelope e{0., 0.};
   if (central == 0.) {
      return e;
   }
   for (std::size_t i = 0; i < sigma.size(); ++i) {
      for (std::size_t j = 0; j < sigma[i].size(); ++j) {
         if ((i == i0 || vary_r) && (j == j0 || vary_f)) {
            const double shift = (sigma[i][j] - central) / std::abs(central);
            e.up = std::max(e.up, shift);
            e.down = std::min(e.down, shift);
         }
      }
   }
   return e;
}

void print_to_terminal(ScaleVariation const &s) {
   auto factors = [](std::vector<double> const &fs) {
      std::string list;
      for (double f : fs) {
         list += fmt::format("{}{:.4g}", list.empty() ? "" : ", ", f);
      }
      return list;
   };
   auto columns = [](Envelope const &e) {
      return fmt::format("  {:>+7.2f} {:>+7.2f}", 100. * e.up, 100. * e.down);
   };
   std::vector<std::string> lines{fmt::format("{:>11}  {:>15}", "", "LO")};
   if (s.nlo) {
      lines[0] += fmt::format("  {:>15}", "NLO");
   }
   for (auto const &v : variations(s)) {
      std::string line = fmt::format("{:>11}:", v.label) +
                         columns(envelope(s, false, v.r, v.f)).substr(1);
      if (s.nlo) {
         line += columns(envelope(s, true, v.r, v.f));
      }
      lines.push_back(line);
   }
   fmt::print("\nScale uncertainty of the total cross section [%]\n");
   if (s.mu_r_factors.size() > 1) {
      fmt::print("muR times {}\n", factors(s.mu_r_factors));
   }
   if (s.mu_f_factors.size() > 1) {
      fmt::print("muF times {}\n", factors(s.mu_f_factors));
   }
   fmt::print("{}\n", std::string(lines[0].size(), '-'));
   for (auto const &line : lines) {
      fmt::print("{}\n", line);
   }
}

void scale_variation_to_json(nlohmann::json &j, ScaleVariation const &s) {
   auto &out = j["uncertainties"]["scale"];
   out["mu_r factors"] = s.mu_r_factors;
   out["mu_f factors"] = s.mu_f_factors;
   for (bool nlo : {false, true}) {
      if (nlo && !s.nlo) {
         continue;
      }
      auto &o = out[nlo ? "NLO" : "LO"];
      // rows: factors of mu_r, columns: factors of mu_f
      o["cross sections"] = nlo ? *s.nlo : s.lo;
      for (auto const &v : variations(s)) {
         const auto e = envelope(s, nlo, v.r, v.f);
         o["relative envelope"][v.key] = {{"up", e.up}, {"down", e.down}};
      }
   }
}
