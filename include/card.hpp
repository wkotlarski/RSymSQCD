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
///                in), ir_method (slicing or dipoles, only for pp_OO; default:
///                slicing)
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
   // [developer]
   int eta_sign = -1;
   double delta = 0.;

   /// Gamma/m for the models: width_over_mass with DS, -1 with DR (a negative
   /// width selects diagram removal)
   double signed_width_over_mass() const {
      return scheme == Scheme::DS ? width_over_mass : -1.;
   }
};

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
