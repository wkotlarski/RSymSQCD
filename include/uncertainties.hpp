#ifndef UNCERTAINTIES_H_
#define UNCERTAINTIES_H_

#include "utils.hpp"

#include <nlohmann/json_fwd.hpp>

#include <functional>
#include <optional>
#include <vector>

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

#endif // UNCERTAINTIES_H_
