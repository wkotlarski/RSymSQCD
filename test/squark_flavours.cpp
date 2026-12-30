// The flavour weights of the channel lists against an explicit enumeration of
// the partonic reactions: all initial states with both beam orderings, all
// final states with the squarks of the first n flavours that conserve the
// flavours, for n = 1 to 5. Also: the names of the channels for --subprocess.

#include "channel_lists.hpp"
#include "models/MRSSM_channels.hpp"
#include "models/MSSM_channels.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <map>
#include <set>
#include <string>
#include <utility>
#include <vector>

#include <gtest/gtest.h>

namespace {

constexpr int n_quarks = 5;
constexpr int gluon = 21;

using Initial = std::pair<int, int>; ///< unordered pair of partons
using Weights = std::map<std::string, std::map<Initial, double>>;

Initial initial(int a, int b) { return std::minmax(a, b); }

// flavour quantum numbers of a set of (s)quarks (negative: anti)
std::array<int, n_quarks + 1> flavour(std::vector<int> const &particles) {
   std::array<int, n_quarks + 1> f{};
   for (int p : particles) {
      if (p != gluon) {
         f.at(std::abs(p)) += p > 0 ? 1 : -1;
      }
   }
   return f;
}

std::vector<int> partons() {
   std::vector<int> p{gluon};
   for (int i = 1; i <= n_quarks; ++i) {
      p.push_back(i);
      p.push_back(-i);
   }
   return p;
}

// calls f(a, b, x) for all beams a, b and an additional parton x (gluon: none)
// that conserve the flavours of the squarks
template <class F> void for_reactions(std::vector<int> const &squarks, F f) {
   for (int a : partons()) {
      for (int b : partons()) {
         for (int x : partons()) {
            auto out = squarks;
            out.push_back(x);
            if (flavour({a, b}) == flavour(out)) {
               f(a, b, x);
            }
         }
      }
   }
}

template <class Channels>
Weights weights(Channels const &channels,
                std::map<std::string, std::string> const &names) {
   Weights w;
   for (auto const &ch : channels) {
      const auto name = names.find(ch.name);
      if (name == names.end()) {
         continue;
      }
      for (auto const &[a, b, weight] : ch.flav) {
         w[name->second][initial(a, b)] += weight;
      }
   }
   return w;
}

// squark antisquark, LL* and RR*
Weights squark_antisquark(int n) {
   Weights w;
   for (int i = 1; i <= n; ++i) {
      for (int j = 1; j <= n; ++j) {
         for_reactions({i, -j}, [&](int a, int b, int x) {
            const bool has_gluon = a == gluon || b == gluon;
            std::string type;
            if (a == gluon && b == gluon) {
               type = "gg";
            } else if (i != j) {
               type = has_gluon ? "gq mixed" : "mixed";
            } else {
               const int q = std::abs(a == gluon ? b : a);
               type = has_gluon ? "gq " : "";
               type += q == i ? "same" : "other";
            }
            if (!has_gluon && x != gluon) {
               return; // q q scattering: finite, of higher order
            }
            w[type][initial(a, b)] += 2;
         });
      }
   }
   return w;
}

const std::map<std::string, std::string> antisquark_names{
   {"qqbar->sqsq*(+g)", "same"},        {"qq'bar->sqsq'*(+g)", "mixed"},
   {"qqbar->sq'sq'*(+g)", "other"},     {"gg->sqsq*(+g)", "gg"},
   {"gq->sq'sq'*(+X)", "gq other"},     {"gq->sqsq*(+X)", "gq same"},
   {"gq->sqsq'*(+X)+h.c.", "gq mixed"}, {"gq->sq'sq'*q", "gq other"},
   {"gq->sqsq*q", "gq same"},           {"gq->sqsq'*q'", "gq mixed"}};

// sqL sqR and the charge conjugate in units of the u u -> suL suR matrix
// elements, which contain the t- and the u-channel: half of them for different
// flavours
Weights squark_squark(int n) {
   Weights w;
   for (int i = 1; i <= n; ++i) {
      for (int j = 1; j <= n; ++j) {
         for (int sign : {1, -1}) {
            for_reactions({sign * i, sign * j}, [&](int a, int b, int) {
               const bool has_gluon = a == gluon || b == gluon;
               w[has_gluon ? "gq" : "qq"][initial(a, b)] += i == j ? 1. : 0.5;
            });
         }
      }
   }
   return w;
}

// sq gl and the charge conjugate, L and R squarks
Weights squark_gluino(int n) {
   Weights w;
   for (int i = 1; i <= n; ++i) {
      for (int sq : {i, -i}) {
         for_reactions({sq}, [&](int a, int b, int x) {
            std::string type;
            if (a == gluon && b == gluon) {
               type = "gg";
            } else if (a == gluon || b == gluon) {
               type = "qg";
            } else if (a == b) {
               type = "qq";
            } else if (a == -b) {
               type = x == -sq && std::abs(a) != i ? "q'q'bar" : "qqbar";
            } else {
               type = (a > 0) == (b > 0) ? "qq'" : "qq'bar";
            }
            w[type][initial(a, b)] += 2;
         });
      }
   }
   return w;
}

const std::map<std::string, std::string> gluino_names{
   {"qg->sqgl(+g)", "qg"},        {"gg->sqglqbar", "gg"},
   {"qqbar->sqglqbar", "qqbar"},  {"q'q'bar->sqglqbar", "q'q'bar"},
   {"qq->sqglq", "qq"},           {"qq'->sqglq'", "qq'"},
   {"qq'bar->sqglq'bar", "qq'bar"}};

// sum over all channels of a list
template <class Channels> std::map<Initial, double> total(Channels const &chs) {
   std::map<Initial, double> w;
   for (auto const &ch : chs) {
      for (auto const &[a, b, weight] : ch.flav) {
         w[initial(a, b)] += weight;
      }
   }
   return w;
}

} // namespace

TEST(SquarkFlavours, SquarkAntisquark) {
   for (int n = 1; n <= n_quarks; ++n) {
      const auto expected = squark_antisquark(n);
      EXPECT_EQ(weights(mrssm_channels(MRSSMPairProcess::sqsqdagger, true, n),
                        antisquark_names),
                expected)
         << "MRSSM, n = " << n;
      EXPECT_EQ(weights(mssm_channels(MSSMPairProcess::sqsqdagger, n),
                        antisquark_names),
                expected)
         << "MSSM, n = " << n;
   }
}

TEST(SquarkFlavours, SquarkSquark) {
   for (int n = 1; n <= n_quarks; ++n) {
      EXPECT_EQ(weights(mrssm_channels(MRSSMPairProcess::sqLsqR_w_cc, true, n),
                        {{"qq->sqLsqR(+g)+cc", "qq"},
                         {"gq->sqLsqRqbar+cc", "gq"}}),
                squark_squark(n))
         << "n = " << n;
   }
}

TEST(SquarkFlavours, SquarkGluino) {
   for (int n = 1; n <= n_quarks; ++n) {
      const auto expected = squark_gluino(n);
      EXPECT_EQ(
         weights(squark_gluino_channels(SquarkGluinoMEs<MRSSM>{}, n),
                 gluino_names),
         expected)
         << "n = " << n;
      // LO: four channels in the MRSSM, one in the MSSM
      EXPECT_EQ(total(mrssm_squark_gluino_lo(n)), expected.at("qg"));
      EXPECT_EQ(total(mssm_squark_gluino_lo(n)), expected.at("qg"));
   }
}

TEST(SquarkFlavours, BornChannelsAreTheSameAtLO) {
   for (int n = 1; n <= n_quarks; ++n) {
      for (auto p :
           {MRSSMPairProcess::sqsqdagger, MRSSMPairProcess::sqLsqR,
            MRSSMPairProcess::sqLsqR_w_cc, MRSSMPairProcess::glglbar}) {
         auto nlo = mrssm_channels(p, true, n);
         std::erase_if(nlo, [](auto const &ch) { return !ch.born; });
         const auto lo = mrssm_channels(p, false, n);
         ASSERT_EQ(lo.size(), nlo.size());
         for (std::size_t i = 0; i < lo.size(); ++i) {
            EXPECT_EQ(lo[i].flav, nlo[i].flav) << lo[i].name << ", n = " << n;
         }
      }
   }
}

TEST(SquarkFlavours, OneToFive) {
   for (int n : {0, 6}) {
      EXPECT_THROW(mrssm_channels(MRSSMPairProcess::sqsqdagger, true, n),
                   std::invalid_argument);
      EXPECT_THROW(mssm_channels(MSSMPairProcess::sqsqdagger, n),
                   std::invalid_argument);
   }
}

// the names for --subprocess need no quotes in a shell and are unique
template <class Channels> void check_options(Channels const &channels) {
   std::set<std::string> options;
   for (auto const &ch : channels) {
      EXPECT_FALSE(ch.option.empty()) << ch.name;
      EXPECT_TRUE(std::ranges::all_of(ch.option, [](unsigned char c) {
         return std::isalnum(c) || c == '_';
      })) << ch.option;
      EXPECT_TRUE(options.insert(ch.option).second) << ch.option;
   }
}

TEST(ChannelNames, PlainAndUnique) {
   for (bool nlo : {false, true}) {
      for (auto p :
           {MRSSMPairProcess::suLsuR, MRSSMPairProcess::suLsuLdagger,
            MRSSMPairProcess::sqsqdagger, MRSSMPairProcess::sqLsqR,
            MRSSMPairProcess::sqLsqR_w_cc, MRSSMPairProcess::glglbar}) {
         check_options(mrssm_channels(p, nlo, n_quarks));
      }
   }
   for (auto p : {MSSMPairProcess::suLsuR, MSSMPairProcess::susu,
                  MSSMPairProcess::suLsuLdagger, MSSMPairProcess::sqsqdagger,
                  MSSMPairProcess::sqsq, MSSMPairProcess::glgl}) {
      check_options(mssm_channels(p, n_quarks));
   }
   check_options(mrssm_squark_gluino_lo(n_quarks));
   check_options(mssm_squark_gluino_lo(n_quarks));
   check_options(squark_gluino_channels(SquarkGluinoMEs<MRSSM>{}, n_quarks));
   check_options(squark_gluino_channels(SquarkGluinoMEs<MSSM>{}, n_quarks));
}
