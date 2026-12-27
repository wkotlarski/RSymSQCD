#include "uncertainties.hpp"
#include "constants.hpp"

#include "LHAPDF/PDFSet.h"
#include "spdlog/fmt/fmt.h"
#include <nlohmann/json.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <exception>
#include <functional>
#include <stdexcept>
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

/// the Born cross section and the sum of the other parts (virtual, S+HC, hard)
/// of all channels
struct Parts {
   double born{}, corrections{};
};

Parts central_parts(std::vector<ChannelResult> const &channels) {
   Parts sum;
   for (ChannelResult const &c : channels) {
      sum.born += c.b[0];
      for (auto const &part : {c.v, c.s, c.h}) {
         sum.corrections += part ? (*part)[0] : 0.;
      }
   }
   return sum;
}

/// for the PDF table 1 + k
Parts varied_parts(std::vector<ChannelResult> const &channels, std::size_t k) {
   Parts sum;
   for (ChannelResult const &c : channels) {
      sum.born += c.b_variations.at(k);
      sum.corrections += c.corrections_variations.at(k);
   }
   return sum;
}

std::string columns(Envelope const &e) {
   return fmt::format("  {:>+7.2f} {:>+7.2f}", 100. * e.up, 100. * e.down);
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
   std::vector<double> born, corrections;
   for (std::size_t j = 0, k = 0; j < fs.size(); ++j) {
      const Parts parts =
         j == central ? central_parts(channels) : varied_parts(channels, k++);
      born.push_back(parts.born);
      corrections.push_back(parts.corrections);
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

void check_pdf_uncertainty(LHAPDF::PDFSet const &set) {
   if (set.size() < 2) {
      throw std::invalid_argument("it has only one member");
   }
   try {
      set.uncertainty(std::vector<double>(set.size(), 1.));
   } catch (std::exception const &e) {
      throw std::invalid_argument(e.what());
   }
}

PDFVariation pdf_variation(std::vector<ChannelResult> const &channels, bool nlo,
                           LHAPDF::PDFSet const &set, std::size_t first,
                           std::vector<double> const &alphas_ratios) {
   PDFVariation result{
      set.name(), set.errorType(), set.errorConfLevel(), {}, {}};
   const Parts central = central_parts(channels);
   result.lo.cross_sections = {central.born};
   std::vector<double> nlo_values{central.born + central.corrections};
   for (std::size_t m = 0; m < alphas_ratios.size(); ++m) {
      const Parts parts = varied_parts(channels, first + m);
      const double k = alphas_ratios[m];
      result.lo.cross_sections.push_back(k * k * parts.born);
      nlo_values.push_back(k * k * (parts.born + k * parts.corrections));
   }
   if (nlo) {
      result.nlo.emplace().cross_sections = std::move(nlo_values);
   }
   for (auto *order : {&result.lo, nlo ? &*result.nlo : nullptr}) {
      if (!order || order->cross_sections[0] == 0.) {
         continue;
      }
      const auto u = set.uncertainty(order->cross_sections);
      const double norm = std::abs(order->cross_sections[0]);
      auto relative = [norm](double plus, double minus) {
         return Envelope{plus / norm, -minus / norm};
      };
      order->uncertainty.total = relative(u.errplus, u.errminus);
      // e.g. symmhessian+as
      if (result.error_type.find('+') != std::string::npos) {
         order->uncertainty.pdf = relative(u.errplus_pdf, u.errminus_pdf);
         order->uncertainty.alphas = relative(u.errplus_par, u.errminus_par);
      }
   }
   return result;
}

void print_to_terminal(PDFVariation const &p) {
   std::vector<std::string> lines{fmt::format("{:>12}  {:>15}", "", "LO")};
   if (p.nlo) {
      lines[0] += fmt::format("  {:>15}", "NLO");
   }
   auto add_line = [&](const char *label, auto const &get) {
      std::string line =
         fmt::format("{:>12}:", label) + columns(get(p.lo.uncertainty)).substr(1);
      if (p.nlo) {
         line += columns(get(p.nlo->uncertainty));
      }
      lines.push_back(line);
   };
   using U = PDFVariation::Uncertainty;
   if (p.lo.uncertainty.pdf) {
      add_line("PDF", [](U const &u) { return *u.pdf; });
      add_line("alpha_s", [](U const &u) { return *u.alphas; });
      add_line("PDF+alpha_s", [](U const &u) { return u.total; });
   } else {
      add_line("PDF", [](U const &u) { return u.total; });
   }
   fmt::print("\nPDF uncertainty of the total cross section [%]\n"
              "{}, {} members ({}), 68% CL{}\n",
              p.set, p.lo.cross_sections.size(), p.error_type,
              p.conf_level > 69.
                 ? fmt::format(" (rescaled from {:g}%)", p.conf_level)
                 : "");
   fmt::print("{}\n", std::string(lines[0].size(), '-'));
   for (auto const &line : lines) {
      fmt::print("{}\n", line);
   }
}

void pdf_variation_to_json(nlohmann::json &j, PDFVariation const &p) {
   auto &out = j["uncertainties"]["pdf"];
   out["set"] = p.set;
   out["error type"] = p.error_type;
   out["confidence level"] = 68.268949;
   auto to_json = [](Envelope const &e) {
      return nlohmann::json{{"up", e.up}, {"down", e.down}};
   };
   auto add = [&](const char *name, PDFVariation::Order const &order) {
      auto &o = out[name];
      // of the members, the central one first
      o["cross sections"] = order.cross_sections;
      auto &u = o["relative uncertainty"];
      if (order.uncertainty.pdf) {
         u["pdf"] = to_json(*order.uncertainty.pdf);
         u["alpha_s"] = to_json(*order.uncertainty.alphas);
         u["pdf and alpha_s"] = to_json(order.uncertainty.total);
      } else {
         u["pdf"] = to_json(order.uncertainty.total);
      }
   };
   add("LO", p.lo);
   if (p.nlo) {
      add("NLO", *p.nlo);
   }
}
