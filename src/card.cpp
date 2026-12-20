#include "card.hpp"

#include <boost/property_tree/ptree.hpp>

#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace {

std::string trim(std::string_view s) {
   const auto first = s.find_first_not_of(" \t");
   if (first == std::string_view::npos) {
      return {};
   }
   const auto last = s.find_last_not_of(" \t");
   return std::string(s.substr(first, last - first + 1));
}

} // anonymous namespace

CardOverride parse_card_override(std::string const &arg) {
   const auto invalid = [&arg](std::string const &why) {
      return std::invalid_argument(
         "invalid run-card override \"" + arg + "\": " + why +
         " (expected section.key=value, e.g. masses.gluino=2500)");
   };

   const auto eq = arg.find('=');
   if (eq == std::string::npos) {
      throw invalid("no '='");
   }
   const std::string key = trim(std::string_view(arg).substr(0, eq));
   const std::string value = trim(std::string_view(arg).substr(eq + 1));

   const auto dot = key.find('.');
   if (dot == std::string::npos ||
       key.find('.', dot + 1) != std::string::npos) {
      throw invalid("the key must be section.key, with exactly one '.'");
   }
   const std::string section = trim(std::string_view(key).substr(0, dot));
   const std::string name = trim(std::string_view(key).substr(dot + 1));
   if (section.empty() || name.empty()) {
      throw invalid("empty section or key");
   }
   if (value.empty()) {
      throw invalid("empty value");
   }
   return {section + '.' + name, value};
}

std::vector<AppliedCardOverride>
apply_card_overrides(boost::property_tree::ptree &card,
                     std::vector<std::string> const &args) {
   std::vector<CardOverride> overrides;
   overrides.reserve(args.size());
   for (auto const &arg : args) {
      overrides.push_back(parse_card_override(arg));
   }

   std::vector<AppliedCardOverride> applied;
   applied.reserve(overrides.size());
   for (auto &[key, value] : overrides) {
      const bool added = !card.get_child_optional(key);
      card.put(key, value);
      applied.push_back({std::move(key), std::move(value), added});
   }
   return applied;
}
