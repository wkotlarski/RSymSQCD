#ifndef RSYMSQCD_CARD_HPP
#define RSYMSQCD_CARD_HPP

#include <boost/property_tree/ptree_fwd.hpp>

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

#endif // RSYMSQCD_CARD_HPP
