// Catani-Seymour dipoles of all NLO channels: in the soft and collinear limits
// their sum must approach the real-emission matrix element, at every azimuth;
// and the correlated Borns must agree with the Born matrix elements

#include "channel_lists.hpp"
#include "correlated_borns.hpp"
#include "models/MRSSM.hpp"
#include "models/MRSSM_channels.hpp"
#include "models/MSSM.hpp"
#include "models/MSSM_channels.hpp"
#include "models/Sgluons.hpp"

#include "gtest/gtest.h"

#include <algorithm>
#include <cmath>
#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace {

using Momenta = XSection_HnonC::Momenta;
using catani_seymour::Vec4;

constexpr double alphas = 0.1;
constexpr double msq = 1300., mO = 1100., mt = 172.;
constexpr double sqrt_s = 5000.;
/// Gamma/m in the DS matrix elements. It violates the collinear limit, by
/// ~1e-3 for 1e-2 and 1e-5 for 1e-3
constexpr double width = 1e-4;

/// 2 -> 3 momenta: parton p[4] with the energy y sqrt(s)/2 at 1 - cos = c to
/// the beam (leg 0: p[0], 1: p[1]) and the azimuth phi; p[2] in the rest frame
/// of p[2] + p[3] at the angles theta, chi
Momenta momenta(double m3, double m4, double y, double c, int leg, double phi,
                double theta, double chi) {
   const double E5 = 0.5 * y * sqrt_s;
   const double sin5 = std::sqrt(c * (2. - c));
   const double cos5 = leg == 0 ? 1. - c : c - 1.;
   const Vec4 p5{E5, E5 * sin5 * std::cos(phi), E5 * sin5 * std::sin(phi),
                 E5 * cos5};
   const double M2 = sqrt_s * sqrt_s * (1. - y), M = std::sqrt(M2);
   const double e = 0.5 * (M2 + m3 * m3 - m4 * m4) / M;
   const double k = std::sqrt(e * e - m3 * m3);
   const Vec4 r{e, k * std::sin(theta) * std::cos(chi),
                k * std::sin(theta) * std::sin(chi), k * std::cos(theta)};
   const double E = sqrt_s - E5;
   const double rp = -(r[1] * p5[1] + r[2] * p5[2] + r[3] * p5[3]);
   const double g = (e + rp / (E + M)) / M;
   const Vec4 p3{(E * e + rp) / M, r[1] - g * p5[1], r[2] - g * p5[2],
                 r[3] - g * p5[3]};
   return {{{0.5 * sqrt_s, 0., 0., 0.5 * sqrt_s},
            {0.5 * sqrt_s, 0., 0., -0.5 * sqrt_s},
            p3,
            {E - p3[0], -p5[1] - p3[1], -p5[2] - p3[2], -p5[3] - p3[3]},
            p5}};
}

/// |sum of dipoles/real emission - 1| at the worst of several azimuths and
/// angles
double deviation(DipoleProcess const &process, XSection_Dipoles const &xsec,
                 double m3, double m4, double y, double c, int leg) {
   double worst = 0.;
   for (double phi : {0.3, 1.1, 2.0, 4.4}) {
      for (double theta : {0.6, 1.3, 2.2}) {
         const Momenta p = momenta(m3, m4, y, c, leg, phi, theta, 0.8);
         worst = std::max(
            worst,
            std::abs(xsec.dipoles(alphas, p) / process.real(alphas, p) - 1.));
      }
   }
   return worst;
}

template <class Model>
void check_channel(Model const &model, NLOChannel<Model> const &ch,
                   HardME<Model> real, double m3, double m4) {
   const DipoleProcess process =
      dipole_process(model, ch, m3, m4, {real, std::nullopt});
   EXPECT_EQ(process.has_dipoles(), ch.has_soft_collinear());
   const XSectionParameters parameters{13e3, 1e3, 1e3, nullptr};
   const XSection_Dipoles xsec(parameters, m3, m4, process, ch.flav, 3, 0);
   for (int leg : {0, 1}) {
      if (!ch.kernels[leg].born) {
         continue;
      }
      SCOPED_TRACE("collinear to leg " + std::to_string(leg));
      for (double y : {0.2, 0.5}) {
         // corrections of relative order theta_5 ~ sqrt(c), with a large
         // coefficient close to an on-shell resonance
         const double d6 = deviation(process, xsec, m3, m4, y, 1e-6, leg);
         const double d8 = deviation(process, xsec, m3, m4, y, 1e-8, leg);
         EXPECT_LT(d6, 0.1);
         EXPECT_LT(d8, 0.01);
         EXPECT_LT(d8, 0.12 * d6 + 1e-4);
      }
   }
   if (ch.born) {
      EXPECT_LT(deviation(process, xsec, m3, m4, 1e-4, 0.4, 0), 3e-3);
      EXPECT_LT(deviation(process, xsec, m3, m4, 1e-6, 0.4, 1), 3e-5);
   }
}

template <class Model>
void check_channels(Model const &model,
                    std::vector<NLOChannel<Model>> const &channels, double m3,
                    double m4) {
   for (auto const &ch : channels) {
      SCOPED_TRACE(ch.name);
      auto const &h = ch.hard;
      for (auto const &[scheme, real] :
           {std::pair{"no resonance", h.no_dr}, std::pair{"DR", h.dr},
            std::pair{"DS", h.ds}, std::pair{"DR, gluino", h.dr_gl},
            std::pair{"DS, gluino", h.ds_gl}}) {
         if (real) {
            SCOPED_TRACE(scheme);
            check_channel(model, ch, real, m3, m4);
         }
      }
   }
}

template <class Model>
void check_borns(Model const &model, double m_squark, double m_gluino) {
   auto mass = [&](ParticleKind k) {
      return k == ParticleKind::Squark   ? m_squark
             : k == ParticleKind::Gluino ? m_gluino
                                         : mO;
   };
   const double s = sqrt_s * sqrt_s;
   for (auto const &b : correlated_borns<Model>()) {
      const double m3 = mass(b.particles[2]), m4 = mass(b.particles[3]);
      for (double T : {-2e6, -9e6, -17e6}) {
         for (int order : {0, 1, 2}) {
            const double born = (model.*b.born)(alphas, s, T, order);
            for (bool swapped : {false, true}) {
               const double t = swapped ? m3 * m3 + m4 * m4 - s - T : T;
               const auto c = correlated_born(model, b, m3, m4, swapped)
                                 .correlators(alphas, s, t, order);
               EXPECT_NEAR(c.born, born, 1e-11 * std::abs(born));
               // colour conservation for each parton
               const double C1 =
                  b.particles[swapped] == ParticleKind::Gluon ? CA : CF;
               EXPECT_NEAR(c.ab + c.initial_final[0][0] + c.initial_final[0][1],
                           -C1 * born, 1e-11 * std::abs(born));
               const double C4 =
                  b.particles[3] == ParticleKind::Squark ? CF : CA;
               EXPECT_NEAR(c.c34 + c.initial_final[0][1] +
                              c.initial_final[1][1],
                           -C4 * born, 1e-11 * std::abs(born));
            }
         }
      }
   }
}

} // namespace

TEST(DipoleLimits, MSSM) {
   for (double mgl : {900., 1600.}) {
      SCOPED_TRACE(mgl);
      const MSSM mssm({mt, mgl, msq, -1., 0., width * mgl, width * msq});
      check_borns(mssm, msq, mgl);
      for (auto p : {MSSMPairProcess::sqsqdagger, MSSMPairProcess::sqsq,
                     MSSMPairProcess::suLsuLdagger}) {
         check_channels(mssm, mssm_channels(p, 5), msq, msq);
      }
      check_channels(mssm, mssm_channels(MSSMPairProcess::glgl, 5), mgl, mgl);
      check_channels(mssm, squark_gluino_channels(mssm_squark_gluino_mes()),
                     msq, mgl);
   }
}

TEST(DipoleLimits, MRSSM) {
   for (double mgl : {900., 1600.}) {
      SCOPED_TRACE(mgl);
      const MRSSM mrssm({mt, mgl, mO, msq, -1., 0., width * mgl, width * msq});
      check_borns(mrssm, msq, mgl);
      for (auto p :
           {MRSSMPairProcess::sqLsqR_w_cc, MRSSMPairProcess::sqsqdagger,
            MRSSMPairProcess::suLsuLdagger}) {
         check_channels(mrssm, mrssm_channels(p, true), msq, msq);
      }
      check_channels(mrssm, mrssm_channels(MRSSMPairProcess::glglbar, true),
                     mgl, mgl);
      check_channels(mrssm, squark_gluino_channels(mrssm_squark_gluino_mes()),
                     msq, mgl);
   }
}

TEST(DipoleLimits, Sgluons) {
   const Sgluons sgluons({mO, mt});
   check_borns(sgluons, 0., 0.);
   const SgluonPairMEs<Sgluons> mes{&Sgluons::matrixTree_uubar_OO,
                                    &Sgluons::matrixTree_gg_OO,
                                    &Sgluons::matrixVirt_uubar_OO,
                                    &Sgluons::matrixVirt_gg_OO,
                                    nullptr,
                                    nullptr,
                                    &Sgluons::matrixHard_uubar_OOg,
                                    &Sgluons::matrixHard_gg_OOg,
                                    &Sgluons::matrixHard_gu_OOu,
                                    &Sgluons::matrixHard_gubar_OOubar};
   check_channels(sgluons, sgluon_pair_channels(mes, true), mO, mO);
}
