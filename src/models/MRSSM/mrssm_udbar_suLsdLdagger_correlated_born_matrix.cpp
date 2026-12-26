std::array<double, 3> MRSSM::matrixCorrelated_udbar_suLsdLdagger(const double alphas, const double S, const double T, const int Dminus4SeriesCoeff) const {
   const double MassGlu2 = pow<2>(MassGlu);
   const double MassSq2 = pow<2>(MassSq);
   const double f = pow<2>(alphas*pi);
   if (Dminus4SeriesCoeff == 0) {
      return {f*((-32*(MassSq2*MassSq2 - 2*MassSq2*T + T*(S + T)))/(9.*pow<2>(MassGlu2 - T))),
              f*((112*(MassSq2*MassSq2 - 2*MassSq2*T + T*(S + T)))/(27.*pow<2>(MassGlu2 - T))),
              f*((-16*(MassSq2*MassSq2 - 2*MassSq2*T + T*(S + T)))/(27.*pow<2>(MassGlu2 - T)))};
   }
   if (Dminus4SeriesCoeff == 1) {
      return {0., 0., 0.};
   }
   if (Dminus4SeriesCoeff == 2) {
      return {0., 0., 0.};
   }
   throw std::invalid_argument("matrixCorrelated_udbar_suLsdLdagger: Dminus4SeriesCoeff must be 0, 1 or 2");
}
