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
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {

std::size_t central_index(std::vector<double> const &factors) {
   return std::find(factors.begin(), factors.end(), 1.) - factors.begin();
}

/// the envelopes to give, the one for the total uncertainty last
std::vector<ScaleChoice> choices(ScaleVariation const &s) {
   const bool r = s.mu_r_factors.size() > 1, f = s.mu_f_factors.size() > 1;
   std::vector<ScaleChoice> result;
   if (r) {
      result.push_back(ScaleChoice::mu_r);
   }
   if (f) {
      result.push_back(ScaleChoice::mu_f);
   }
   if (r && f) {
      result.push_back(ScaleChoice::all);
      result.push_back(ScaleChoice::restricted);
   }
   return result;
}

/// key in the JSON output
const char *key(ScaleChoice c) {
   switch (c) {
   case ScaleChoice::mu_r:
      return "mu_r";
   case ScaleChoice::mu_f:
      return "mu_f";
   case ScaleChoice::all:
      return "mu_r and mu_f";
   case ScaleChoice::restricted:
      return "mu_r and mu_f, ratio at most 2";
   }
   throw std::invalid_argument("unknown ScaleChoice");
}

/// ratio: of the factors of muR and muF
bool is_in(ScaleChoice c, bool central_r, bool central_f, double ratio) {
   switch (c) {
   case ScaleChoice::mu_r:
      return central_f;
   case ScaleChoice::mu_f:
      return central_r;
   case ScaleChoice::all:
      return true;
   case ScaleChoice::restricted: {
      constexpr double max = 2. * (1. + 1e-9); // rounding, e.g. of sqrt(2)
      return ratio <= max && 1. / ratio <= max;
   }
   }
   throw std::invalid_argument("unknown ScaleChoice");
}

/// number of combinations of the factors, with the central one
std::size_t points(ScaleChoice c, ScaleVariation const &s) {
   std::size_t n = 0;
   for (double r : s.mu_r_factors) {
      for (double f : s.mu_f_factors) {
         n += is_in(c, r == 1., f == 1., r / f) ? 1 : 0;
      }
   }
   return n;
}

/// for the terminal: muR, muF or the number of points if both are varied, e.g.
/// 9-point (all) and 7-point (restricted)
std::string label(ScaleChoice c, ScaleVariation const &s) {
   switch (c) {
   case ScaleChoice::mu_r:
      return "muR";
   case ScaleChoice::mu_f:
      return "muF";
   case ScaleChoice::all:
   case ScaleChoice::restricted:
      return fmt::format("{}-point", points(c, s));
   }
   throw std::invalid_argument("unknown ScaleChoice");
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

struct Row {
   std::string label;
   Envelope lo;
   std::optional<Envelope> nlo;
};

/// in %, LO and NLO centred above their two columns; the tables of all
/// uncertainties have the same columns
void print_table(std::vector<Row> const &rows) {
   constexpr std::size_t label_width = 11;
   const bool nlo = rows.at(0).nlo.has_value();
   fmt::print("{}\n{:>{}}", std::string(nlo ? 45 : 28, '-'), "LO",
              label_width + 11);
   fmt::print("{}\n", nlo ? fmt::format("{:>17}", "NLO") : "");
   for (Row const &row : rows) {
      fmt::print("{:>{}}: {:>+7.2f} {:>+7.2f}", row.label, label_width,
                 100. * row.lo.up, 100. * row.lo.down);
      if (row.nlo) {
         fmt::print("  {:>+7.2f} {:>+7.2f}", 100. * row.nlo->up,
                    100. * row.nlo->down);
      }
      fmt::print("\n");
   }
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

Envelope envelope(ScaleVariation const &s, bool nlo, ScaleChoice choice) {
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
         if (is_in(choice, i == i0, j == j0,
                   s.mu_r_factors[i] / s.mu_f_factors[j])) {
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
   std::vector<Row> rows;
   // both scales varied
   const std::size_t n_all = points(ScaleChoice::all, s),
                     n_restricted = points(ScaleChoice::restricted, s);
   const bool both = choices(s).back() == ScaleChoice::restricted;
   for (ScaleChoice c : choices(s)) {
      if (c == ScaleChoice::all && n_all == n_restricted) {
         continue; // the same envelope
      }
      rows.push_back({label(c, s), envelope(s, false, c), {}});
      if (s.nlo) {
         rows.back().nlo = envelope(s, true, c);
      }
   }
   fmt::print("\nScale uncertainty of the total cross section [%]\n");
   if (s.mu_r_factors.size() > 1) {
      fmt::print("muR times {}\n", factors(s.mu_r_factors));
   }
   if (s.mu_f_factors.size() > 1) {
      fmt::print("muF times {}\n", factors(s.mu_f_factors));
   }
   if (both && n_all != n_restricted) {
      fmt::print("{}-point: all combinations of muR and muF\n"
                 "{}-point: only those whose factors differ by at most 2\n",
                 n_all, n_restricted);
   } else if (both) {
      fmt::print("{}-point: all combinations of muR and muF\n", n_all);
   }
   print_table(rows);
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
      for (ScaleChoice c : choices(s)) {
         const auto e = envelope(s, nlo, c);
         o["relative envelope"][key(c)] = {{"up", e.up}, {"down", e.down}};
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
      if (order) {
         // LHAPDF gives an uncertainty, e.g. 0, also with a NaN among them
         auto const &sigma = order->cross_sections;
         const auto bad =
            std::find_if_not(sigma.begin(), sigma.end(),
                             [](double s) { return std::isfinite(s); });
         if (bad != sigma.end()) {
            throw std::runtime_error(
               fmt::format("the {} cross section for member {} of {} is {}",
                           order == &result.lo ? "LO" : "NLO",
                           bad - sigma.begin(), result.set, *bad));
         }
      }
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
   std::vector<Row> rows;
   auto add_row = [&](const char *label, auto const &get) {
      rows.push_back({label, get(p.lo.uncertainty), {}});
      if (p.nlo) {
         rows.back().nlo = get(p.nlo->uncertainty);
      }
   };
   using U = PDFVariation::Uncertainty;
   if (p.lo.uncertainty.pdf) {
      add_row("PDF", [](U const &u) { return *u.pdf; });
      add_row("alpha_s", [](U const &u) { return *u.alphas; });
      add_row("PDF+alpha_s", [](U const &u) { return u.total; });
   } else {
      add_row("PDF", [](U const &u) { return u.total; });
   }
   fmt::print("\nPDF uncertainty of the total cross section [%]\n"
              "{}, {} members ({}), 68% CL{}\n",
              p.set, p.lo.cross_sections.size(), p.error_type,
              p.conf_level > 69.
                 ? fmt::format(" (rescaled from {:g}%)", p.conf_level)
                 : "");
   print_table(rows);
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

TotalUncertainty total_uncertainty(ScaleVariation const &s,
                                   PDFVariation const &p) {
   if (choices(s).empty()) {
      throw std::invalid_argument("total_uncertainty: no scale is varied");
   }
   auto sum = [](Envelope const &a, Envelope const &b) {
      return Envelope{a.up + b.up, a.down + b.down};
   };
   const ScaleChoice c = choices(s).back();
   TotalUncertainty result{
      c, sum(envelope(s, false, c), p.lo.uncertainty.total), {}};
   if (s.nlo && p.nlo) {
      result.nlo = sum(envelope(s, true, c), p.nlo->uncertainty.total);
   }
   return result;
}

void print_to_terminal(TotalUncertainty const &t, ScaleVariation const &s) {
   fmt::print("\nScale ({}) and PDF uncertainty added linearly [%]\n",
              label(t.scale, s));
   print_table({{"scale + PDF", t.lo, t.nlo}});
}

void total_uncertainty_to_json(nlohmann::json &j, TotalUncertainty const &t) {
   auto &out = j["uncertainties"]["scale and pdf"];
   out["combination"] = "linear sum";
   out["scale"] = key(t.scale);
   out["LO"]["relative uncertainty"] = {{"up", t.lo.up}, {"down", t.lo.down}};
   if (t.nlo) {
      out["NLO"]["relative uncertainty"] = {{"up", t.nlo->up},
                                            {"down", t.nlo->down}};
   }
}
