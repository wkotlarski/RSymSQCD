#ifndef UNCERTAINTIES_H_
#define UNCERTAINTIES_H_

#include "utils.hpp"

#include <nlohmann/json_fwd.hpp>

#include <cstddef>
#include <functional>
#include <optional>
#include <string>
#include <vector>

namespace LHAPDF {
class PDFSet;
}

/// Total cross sections for factors of the renormalisation and factorisation
/// scale
struct ScaleVariation {
   /// sorted, with 1 (the central scale)
   std::vector<double> mu_r_factors, mu_f_factors;
   /// in fb: [i][j] for mu_r_factors[i] and mu_f_factors[j]
   std::vector<std::vector<double>> lo;
   std::optional<std::vector<std::vector<double>>> nlo;
};

/// The variation with muR is exact and needs no integration: all partonic
/// cross sections are alpha_s^2 (Born) or alpha_s^3 times functions that depend
/// on muR only through the ln(muR) of the renormalisation of alpha_s with 5
/// flavours. The variation with muF comes from ChannelResult's variations, in
/// the order of the factors without 1.
/// alphas: alpha_s for a factor of muR
ScaleVariation scale_variation(std::vector<ChannelResult> const &channels,
                               bool nlo, std::vector<double> mu_r_factors,
                               std::vector<double> mu_f_factors,
                               std::function<double(double)> const &alphas);

/// largest deviations from the central value, relative to it
struct Envelope {
   double up, down; ///< up >= 0, down <= 0
};
/// over the factors of muR (vary_r) and of muF (vary_f)
Envelope envelope(ScaleVariation const &, bool nlo, bool vary_r, bool vary_f);

void print_to_terminal(ScaleVariation const &);
void scale_variation_to_json(nlohmann::json &, ScaleVariation const &);

/// Total cross sections for the members of a PDF set
struct PDFVariation {
   /// deviations from the central member relative to its cross section, for a
   /// confidence level of 68.27 % (1 sigma)
   struct Uncertainty {
      Envelope total;
      /// sets with members for other values of alpha_s: the two parts
      std::optional<Envelope> pdf, alphas;
   };
   struct Order {
      std::vector<double> cross_sections; ///< of the members, in fb
      Uncertainty uncertainty;
   };
   std::string set, error_type; ///< names of LHAPDF
   double conf_level; ///< of the set's members in %, -1 for replicas
   Order lo;
   std::optional<Order> nlo;
};

/// From ChannelResult's variations, those of member 1, 2, ... from index first
/// on. alphas_ratios: alpha_s(muR) of these members divided by that of the
/// central one, which rescales the Born with its square and the corrections
/// with its cube. The uncertainty is that of LHAPDF (Hessian, symmetric
/// Hessian, replicas; also combined with alpha_s).
PDFVariation pdf_variation(std::vector<ChannelResult> const &channels, bool nlo,
                           LHAPDF::PDFSet const &set, std::size_t first,
                           std::vector<double> const &alphas_ratios);

/// throws std::invalid_argument if the set has no uncertainty: one member or an
/// error type that LHAPDF doesn't know
void check_pdf_uncertainty(LHAPDF::PDFSet const &set);

void print_to_terminal(PDFVariation const &);
void pdf_variation_to_json(nlohmann::json &, PDFVariation const &);

#endif // UNCERTAINTIES_H_
