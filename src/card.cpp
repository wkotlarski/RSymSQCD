#include "card.hpp"

#include <boost/property_tree/ptree.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <set>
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

std::string to_string(IRMethod method) {
   return method == IRMethod::Slicing ? "slicing" : "dipoles";
}

PartValues parse_part_values(std::vector<std::string> const &args,
                             PartValues values, int minimum) {
   const std::map<std::string, int *> parts{{"born", &values.born},
                                            {"virt", &values.virt},
                                            {"sc", &values.sc},
                                            {"hard", &values.hard}};
   for (std::string const &arg : args) {
      for (std::size_t begin = 0; begin <= arg.size();) {
         const std::size_t end = std::min(arg.find(',', begin), arg.size());
         const std::string item =
            trim(std::string_view(arg).substr(begin, end - begin));
         const std::size_t equal = std::min(item.find('='), item.size());
         const auto part = parts.find(trim(item.substr(0, equal)));
         if (part == parts.end() || equal == item.size()) {
            throw std::invalid_argument(
               "\"" + item +
               "\" isn't part=n with part = born, virt, sc or hard");
         }
         const std::string number = trim(item.substr(equal + 1));
         std::size_t pos = 0;
         int n = 0;
         try {
            n = std::stoi(number, &pos);
         } catch (std::exception const &) {
            pos = 0;
         }
         if (pos == 0 || pos != number.size() || n < minimum) {
            throw std::invalid_argument("\"" + item +
                                        "\" needs an integer of at least " +
                                        std::to_string(minimum));
         }
         *part->second = n;
         begin = end + 1;
      }
   }
   return values;
}

std::vector<double> parse_scale_factors(std::string const &value) {
   auto number = [](std::string const &s) {
      std::size_t pos = 0;
      double x = 0.;
      try {
         x = std::stod(s, &pos);
      } catch (std::exception const &) {
         pos = 0;
      }
      if (pos == 0 || pos != s.size() || !std::isfinite(x)) {
         throw std::invalid_argument("\"" + s + "\" isn't a number");
      }
      return x;
   };

   std::string list = trim(value);
   const bool brackets = !list.empty() && list.front() == '[';
   if (brackets) {
      if (list.back() != ']') {
         throw std::invalid_argument("no closing ]");
      }
      list = trim(std::string_view(list).substr(1, list.size() - 2));
   }

   if (!brackets && list.find_first_of(",/") == std::string::npos) {
      const double n = number(list);
      constexpr int max_points = 99;
      if (n != std::round(n) || n < 1. || n > max_points ||
          static_cast<int>(n) % 2 == 0) {
         throw std::invalid_argument(
            "an odd number of points (1 to 99) or a list of factors, "
            "e.g. 1/2, 1, 2");
      }
      const int half = static_cast<int>(n) / 2;
      std::vector<double> factors;
      for (int i = -half; i <= half; ++i) {
         factors.push_back(i == 0 ? 1.
                                  : std::exp2(static_cast<double>(i) / half));
      }
      return factors;
   }

   std::vector<double> factors{1.};
   for (std::size_t begin = 0; begin <= list.size();) {
      const std::size_t end = std::min(list.find(',', begin), list.size());
      const std::string item =
         trim(std::string_view(list).substr(begin, end - begin));
      const auto slash = item.find('/');
      const double factor =
         slash == std::string::npos
            ? number(item)
            : number(trim(std::string_view(item).substr(0, slash))) /
                 number(trim(std::string_view(item).substr(slash + 1)));
      if (!(factor > 0.) || !std::isfinite(factor)) {
         throw std::invalid_argument("the factor " + item + " isn't positive");
      }
      factors.push_back(factor);
      begin = end + 1;
   }
   std::sort(factors.begin(), factors.end());
   factors.erase(std::unique(factors.begin(), factors.end()), factors.end());
   return factors;
}

std::string to_string(Scheme scheme) {
   return scheme == Scheme::DS ? "DS" : "DR";
}

namespace {

/// collects the problems of a run card, to report all of them at once
class CardReader {
 public:
   explicit CardReader(boost::property_tree::ptree const &card) : card_(card) {}

   void error(std::string const &message) { errors_.push_back(message); }
   std::vector<std::string> const &errors() const { return errors_; }

   std::optional<std::string> raw(std::string const &key) const {
      if (auto v = card_.get_optional<std::string>(key)) {
         return trim(*v);
      }
      return std::nullopt;
   }

   std::optional<std::string> string(std::string const &key, bool required) {
      auto v = raw(key);
      if (!v || v->empty()) {
         if (required) {
            error("missing " + key);
         }
         return std::nullopt;
      }
      return v;
   }

   std::optional<double> number(std::string const &key, bool required) {
      const auto v = string(key, required);
      if (!v) {
         return std::nullopt;
      }
      try {
         std::size_t pos = 0;
         const double x = std::stod(*v, &pos);
         if (pos == v->size() && std::isfinite(x)) {
            return x;
         }
      } catch (std::exception const &) {
      }
      error(key + " = " + *v + " isn't a number");
      return std::nullopt;
   }

   std::optional<double> positive(std::string const &key, bool required) {
      const auto x = number(key, required);
      if (x && *x <= 0.) {
         error(key + " must be positive");
         return std::nullopt;
      }
      return x;
   }

   std::optional<int> integer(std::string const &key, bool required) {
      const auto x = number(key, required);
      if (x && (*x != std::round(*x) ||
                std::abs(*x) > std::numeric_limits<int>::max())) {
         error(key + " must be an integer");
         return std::nullopt;
      }
      return x ? std::optional<int>(static_cast<int>(*x)) : std::nullopt;
   }

   bool has(std::string const &key) const { return raw(key).has_value(); }

 private:
   boost::property_tree::ptree const &card_;
   std::vector<std::string> errors_;
};

const std::map<std::string, std::set<std::string>> card_keys{
   {"collider", {"sqrt_s", "pdf", "mu_r", "mu_f"}},
   {"process", {"model", "process", "order", "squark_flavours"}},
   {"masses", {"squarks", "gluino", "top", "pseudoscalar_sgluon", "sgluon"}},
   {"technical",
    {"delta_s", "delta_c", "scheme", "width_over_mass", "loop_library",
     "ir_method"}},
   {"uncertainties", {"mu_r", "mu_f", "pdf"}},
   {"developer", {"eta_sign", "delta"}}};

/// the masses each model needs (and allows)
const std::map<std::string, std::set<std::string>> model_masses{
   {"MRSSM", {"squarks", "gluino", "top", "pseudoscalar_sgluon"}},
   {"MSSM", {"squarks", "gluino", "top"}},
   {"Sgluons", {"sgluon", "top"}}};

constexpr const char *old_format_hint =
   "this run card has the format before version 1.0.0; rename [collider "
   "setup] to [collider], sqrt_S to sqrt_s, [technical parameters] to "
   "[technical], dS to delta_s, dC to delta_c; WidthOverMass < 0 becomes "
   "scheme = DR, WidthOverMass > 0 becomes scheme = DS and width_over_mass = "
   "<value>; eta_sign and delta move to [developer] (or are left out: "
   "defaults -1 and 0). utils/convert_run_card.py in the git repository "
   "converts a card.";

} // anonymous namespace

RunCard read_run_card(boost::property_tree::ptree const &card) {
   CardReader r(card);

   if (card.get_child_optional("collider setup") ||
       card.get_child_optional("technical parameters")) {
      throw std::invalid_argument(old_format_hint);
   }

   // unknown sections and keys (also top-level entries outside a section)
   for (auto const &[section, keys] : card) {
      const auto known = card_keys.find(section);
      if (known == card_keys.end()) {
         r.error(keys.empty() && !keys.data().empty()
                    ? "entry " + section + " outside of a section"
                    : "unknown section [" + section + "]");
         continue;
      }
      for (auto const &key : keys) {
         if (!known->second.count(key.first)) {
            r.error("unknown key " + section + "." + key.first);
         }
      }
   }

   RunCard c;
   c.sqrt_s = r.positive("collider.sqrt_s", true).value_or(0.);
   c.pdf = r.string("collider.pdf", true).value_or("");
   c.mu_r = r.positive("collider.mu_r", true).value_or(0.);
   c.mu_f = r.positive("collider.mu_f", true).value_or(0.);

   c.model = r.string("process.model", true).value_or("");
   c.process = r.string("process.process", true).value_or("");
   c.order = r.string("process.order", true).value_or("");
   if (!c.order.empty() && c.order != "LO" && c.order != "NLO") {
      r.error("process.order = " + c.order + ": LO or NLO");
   }
   const auto masses = model_masses.find(c.model);
   if (!c.model.empty() && masses == model_masses.end()) {
      r.error("process.model = " + c.model + ": MRSSM, MSSM or Sgluons");
   }
   if (r.has("process.squark_flavours")) {
      if (c.model != "MSSM") {
         r.error("process.squark_flavours is only for the MSSM");
      } else if (auto n = r.integer("process.squark_flavours", false)) {
         if (*n < 1 || *n > 5) {
            r.error("process.squark_flavours must be 1 to 5");
         } else {
            c.squark_flavours = *n;
         }
      }
   }

   if (masses != model_masses.end()) {
      auto mass = [&](std::string const &name) -> std::optional<double> {
         const std::string key = "masses." + name;
         if (!masses->second.count(name)) {
            if (r.has(key)) {
               r.error(key + " isn't a parameter of the " + c.model);
            }
            return std::nullopt;
         }
         return r.positive(key, true);
      };
      c.squarks = mass("squarks");
      c.gluino = mass("gluino");
      c.top = mass("top");
      c.pseudoscalar_sgluon = mass("pseudoscalar_sgluon");
      c.sgluon = mass("sgluon");
   }

   c.delta_s = r.positive("technical.delta_s", false).value_or(c.delta_s);
   c.delta_c = r.positive("technical.delta_c", false).value_or(c.delta_c);
   if (c.delta_s >= 1.) {
      r.error("technical.delta_s must be below 1");
   }
   if (c.delta_c >= 1.) {
      r.error("technical.delta_c must be below 1");
   }
   if (const auto scheme = r.string("technical.scheme", false)) {
      if (*scheme == "DR") {
         c.scheme = Scheme::DR;
      } else if (*scheme == "DS") {
         c.scheme = Scheme::DS;
      } else {
         r.error("technical.scheme = " + *scheme + ": DR or DS");
      }
   }
   const auto width = r.positive("technical.width_over_mass", false);
   if (c.scheme == Scheme::DS) {
      c.width_over_mass = width.value_or(c.width_over_mass);
   } else {
      if (r.has("technical.width_over_mass")) {
         r.error("technical.width_over_mass is only for scheme = DS");
      }
      c.width_over_mass = 0.;
   }

   if (const auto method = r.string("technical.ir_method", false)) {
      if (*method == "dipoles") {
         c.ir_method = IRMethod::Dipoles;
      } else if (*method != "slicing") {
         r.error("technical.ir_method = " + *method + ": slicing or dipoles");
      }
   }

   if (const auto library = r.string("technical.loop_library", false)) {
      if (*library == "LoopTools" || *library == "Collier") {
         c.loop_library = *library;
      } else {
         r.error("technical.loop_library = " + *library +
                 ": LoopTools or Collier");
      }
   }

   for (auto [key, factors] : {std::pair{"uncertainties.mu_r", &c.mu_r_factors},
                               {"uncertainties.mu_f", &c.mu_f_factors}}) {
      if (const auto value = r.string(key, false)) {
         try {
            *factors = parse_scale_factors(*value);
         } catch (std::invalid_argument const &e) {
            r.error(std::string(key) + " = " + *value + ": " + e.what());
         }
      }
   }

   if (const auto value = r.string("uncertainties.pdf", false)) {
      if (*value != "yes" && *value != "no") {
         r.error("uncertainties.pdf must be yes or no");
      }
      c.pdf_uncertainty = *value == "yes";
   }
   if (c.ir_method == IRMethod::Dipoles &&
       (c.pdf_uncertainty || c.mu_r_factors.size() > 1 ||
        c.mu_f_factors.size() > 1)) {
      r.error("[uncertainties] aren't implemented for technical.ir_method = "
              "dipoles: use slicing");
   }

   if (const auto eta = r.integer("developer.eta_sign", false)) {
      if (*eta != 1 && *eta != -1) {
         r.error("developer.eta_sign must be -1 or 1");
      } else {
         c.eta_sign = *eta;
      }
   }
   c.delta = r.number("developer.delta", false).value_or(c.delta);

   if (!r.errors().empty()) {
      std::string message = "invalid run card:";
      for (auto const &e : r.errors()) {
         message += "\n   " + e;
      }
      throw std::invalid_argument(message);
   }
   return c;
}
