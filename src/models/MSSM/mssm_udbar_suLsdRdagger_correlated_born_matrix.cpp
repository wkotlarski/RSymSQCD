std::array<double, 3> MSSM::matrixCorrelated_udbar_suLsdRdagger(const double alphas, const double S, const double T, const int Dminus4SeriesCoeff) const {
   const double MassGlu2 = pow<2>(MassGlu);
   const double f = pow<2>(alphas*pi);
   if (Dminus4SeriesCoeff == 0) {
      return {f*((32*MassGlu2*S)/(9.*pow<2>(MassGlu2 - T))),
              f*((-112*MassGlu2*S)/(27.*pow<2>(MassGlu2 - T))),
              f*((16*MassGlu2*S)/(27.*pow<2>(MassGlu2 - T)))};
   }
   if (Dminus4SeriesCoeff == 1) {
      return {0., 0., 0.};
   }
   if (Dminus4SeriesCoeff == 2) {
      return {0., 0., 0.};
   }
   throw std::invalid_argument("matrixCorrelated_udbar_suLsdRdagger: Dminus4SeriesCoeff must be 0, 1 or 2");
}
