#ifndef RSYMSQCD_CARD_HPP
#define RSYMSQCD_CARD_HPP

#include "ir_method.hpp"

#include <boost/property_tree/ptree_fwd.hpp>

#include <optional>
#include <string>
#include <vector>

/// One override of a run-card entry, "section.key=value", from the command
/// line.
struct CardOverride {
   std::string key; ///< "section.key"
   std::string value;
};

/// Parses "section.key=value" (spaces around key and value are ignored);
/// throws std::invalid_argument if it isn't of that form.
CardOverride parse_card_override(std::string const &arg);

/// An override after it was applied to the run card.
struct AppliedCardOverride {
   std::string key;
   std::string value;
   bool added; ///< the key wasn't in the run card before
};

/// Applies the overrides to the run card in the given order (a later one wins);
/// throws std::invalid_argument for a malformed override, before changing the
/// card.
std::vector<AppliedCardOverride>
apply_card_overrides(boost::property_tree::ptree &card,
                     std::vector<std::string> const &args);

/// A number for each part of the cross section (--precision, --verbosity)
struct PartValues {
   int born, virt, sc, hard;
};
/// Sets values from options "part=n,part=n,..." with the names of the members
/// (a later one wins). Throws std::invalid_argument with the reason for an
/// unknown part or an n that isn't an integer >= minimum.
PartValues parse_part_values(std::vector<std::string> const &args,
                             PartValues defaults, int minimum);

/// Treatment of on-shell intermediate states in the real emission
enum class Scheme {
   DR, ///< diagram removal
   DS  ///< diagram subtraction, with widths width_over_mass * mass
};

/// A run card, as read and checked by read_run_card. Format (INI):
///
///   [collider]   sqrt_s, pdf, mu_r, mu_f
///   [process]    model (MRSSM, MSSM, Sgluons), process, order (LO, NLO),
///                squark_flavours (MSSM only, optional, default 5)
///   [masses]     MRSSM: squarks, gluino, top, pseudoscalar_sgluon;
///                MSSM: squarks, gluino, top; Sgluons: sgluon, top
///   [technical]  optional: delta_s (1e-5), delta_c (1e-6), scheme (DS),
///                width_over_mass (1e-3, not allowed with scheme = DR),
///                loop_library (LoopTools or Collier; default: Collier if built
///                in), ir_method (slicing or dipoles; default:
///                slicing)
///   [uncertainties] optional: mu_r, mu_f (scale variation, see
///                parse_scale_factors), pdf (yes or no: the members of the PDF
///                set); default: none. Not with ir_method = dipoles yet
///   [developer]  optional: eta_sign (-1 or 1, default -1), delta (0)
struct RunCard {
   // [collider]
   double sqrt_s{};
   std::string pdf;
   double mu_r{};
   double mu_f{};
   // [process]
   std::string model;
   std::string process;
   std::string order;
   int squark_flavours = 5;
   // [masses]; those the model doesn't use are empty
   std::optional<double> squarks;
   std::optional<double> gluino;
   std::optional<double> top;
   std::optional<double> pseudoscalar_sgluon;
   std::optional<double> sgluon;
   // [technical]
   double delta_s = 1e-5;
   double delta_c = 1e-6;
   Scheme scheme = Scheme::DS;
   double width_over_mass = 1e-3; ///< Gamma/m with DS, 0 with DR
   std::optional<std::string>
      loop_library; ///< "LoopTools" or "Collier"; empty: the default
   IRMethod ir_method = IRMethod::Slicing;
   // [uncertainties]: factors of the central scales, sorted, with 1
   std::vector<double> mu_r_factors{1.};
   std::vector<double> mu_f_factors{1.};
   bool pdf_uncertainty = false;
   // [developer]
   int eta_sign = -1;
   double delta = 0.;

   /// Gamma/m for the models: width_over_mass with DS, -1 with DR (a negative
   /// width selects diagram removal)
   double signed_width_over_mass() const {
      return scheme == Scheme::DS ? width_over_mass : -1.;
   }
};

/// Scale variation: an odd integer n (n factors from 1/2 to 2, equidistant in
/// ln mu; 1: no variation) or a list of factors, e.g. "1/2, 1, 2" (brackets
/// around it are optional; needed for a list of one factor). Returns the
/// factors sorted, 1 always included; throws std::invalid_argument with the
/// reason.
std::vector<double> parse_scale_factors(std::string const &value);

/// "DR" or "DS"
std::string to_string(Scheme);
/// "slicing" or "dipoles"
std::string to_string(IRMethod);

/// Reads and checks a run card: unknown sections or keys, missing, malformed
/// or out-of-range values, masses the model doesn't need, and cards in the
/// format before version 1.0.0 (with a hint how to convert them). Throws
/// std::invalid_argument listing all problems.
RunCard read_run_card(boost::property_tree::ptree const &card);

#endif // RSYMSQCD_CARD_HPP
