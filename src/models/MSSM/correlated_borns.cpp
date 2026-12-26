#include "correlated_borns.hpp"
#include "models/MSSM.hpp"

#include <vector>

// the functions are written by generate_soft_eikonal.wl
template <>
std::vector<CorrelatedBornMEs<MSSM>> const &correlated_borns<MSSM>() {
   constexpr auto q = ParticleKind::Quark;
   constexpr auto g = ParticleKind::Gluon;
   constexpr auto sq = ParticleKind::Squark;
   constexpr auto gl = ParticleKind::Gluino;
   static const std::vector<CorrelatedBornMEs<MSSM>> borns{
      {&MSSM::matrixTree_uu_suLsuR,
       &MSSM::matrixCorrelated_uu_suLsuR,
       nullptr,
       {q, q, sq, sq}},
      {&MSSM::matrixTree_ud_suLsdR,
       &MSSM::matrixCorrelated_ud_suLsdR,
       nullptr,
       {q, q, sq, sq}},
      {&MSSM::matrixTree_uubar_suLsuLdagger,
       &MSSM::matrixCorrelated_uubar_suLsuLdagger,
       nullptr,
       {q, q, sq, sq}},
      {&MSSM::matrixTree_ddbar_suLsuLdagger,
       &MSSM::matrixCorrelated_ddbar_suLsuLdagger,
       nullptr,
       {q, q, sq, sq}},
      {&MSSM::matrixTree_gg_suLsuLdagger,
       &MSSM::matrixCorrelated_gg_suLsuLdagger,
       &MSSM::matrixPolarisation_gg_suLsuLdagger,
       {g, g, sq, sq}},
      {&MSSM::matrixTree_udbar_suLsdLdagger,
       &MSSM::matrixCorrelated_udbar_suLsdLdagger,
       nullptr,
       {q, q, sq, sq}},
      {&MSSM::matrixTree_uubar_suLsuRdagger,
       &MSSM::matrixCorrelated_uubar_suLsuRdagger,
       nullptr,
       {q, q, sq, sq}},
      {&MSSM::matrixTree_udbar_suLsdRdagger,
       &MSSM::matrixCorrelated_udbar_suLsdRdagger,
       nullptr,
       {q, q, sq, sq}},
      {&MSSM::matrixTree_uu_suLsuL,
       &MSSM::matrixCorrelated_uu_suLsuL,
       nullptr,
       {q, q, sq, sq}},
      {&MSSM::matrixTree_ud_suLsdL,
       &MSSM::matrixCorrelated_ud_suLsdL,
       nullptr,
       {q, q, sq, sq}},
      {&MSSM::matrixTree_uubar_glgl,
       &MSSM::matrixCorrelated_uubar_glgl,
       nullptr,
       {q, q, gl, gl}},
      {&MSSM::matrixTree_gg_glgl,
       &MSSM::matrixCorrelated_gg_glgl,
       &MSSM::matrixPolarisation_gg_glgl,
       {g, g, gl, gl}},
      {&MSSM::matrixTree_ug_suLgl,
       &MSSM::matrixCorrelated_ug_suLgl,
       &MSSM::matrixPolarisation_ug_suLgl,
       {q, g, sq, gl}},
   };
   return borns;
}
