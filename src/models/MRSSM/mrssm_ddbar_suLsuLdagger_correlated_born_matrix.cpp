std::array<double, 3> MRSSM::matrixCorrelated_ddbar_suLsuLdagger(const double alphas, const double S, const double T, const int Dminus4SeriesCoeff) const {
   const double MassSq2 = pow<2>(MassSq);
   const double f = pow<2>(alphas*pi);
   if (Dminus4SeriesCoeff == 0) {
      return {f*((-64*(MassSq2*MassSq2 - 2*MassSq2*T + T*(S + T)))/(9.*(S*S))),
              f*((-32*(MassSq2*MassSq2 - 2*MassSq2*T + T*(S + T)))/(27.*(S*S))),
              f*((224*(MassSq2*MassSq2 - 2*MassSq2*T + T*(S + T)))/(27.*(S*S)))};
   }
   if (Dminus4SeriesCoeff == 1) {
      return {0., 0., 0.};
   }
   if (Dminus4SeriesCoeff == 2) {
      return {0., 0., 0.};
   }
   throw std::invalid_argument("matrixCorrelated_ddbar_suLsuLdagger: Dminus4SeriesCoeff must be 0, 1 or 2");
}
