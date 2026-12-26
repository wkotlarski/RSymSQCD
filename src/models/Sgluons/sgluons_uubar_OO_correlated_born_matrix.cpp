std::array<double, 3> Sgluons::matrixCorrelated_uubar_OO(const double alphas, const double S, const double T, const int Dminus4SeriesCoeff) const {
   const double MassO2 = pow<2>(MassO);
   const double f = pow<2>(alphas*pi);
   if (Dminus4SeriesCoeff == 0) {
      return {f*((-64*(MassO2*MassO2 - 2*MassO2*T + T*(S + T)))/(3.*(S*S))),
              f*((-32*(MassO2*MassO2 - 2*MassO2*T + T*(S + T)))/(9.*(S*S))),
              f*((16*(MassO2*MassO2 - 2*MassO2*T + T*(S + T)))/(S*S))};
   }
   if (Dminus4SeriesCoeff == 1) {
      return {0., 0., 0.};
   }
   if (Dminus4SeriesCoeff == 2) {
      return {0., 0., 0.};
   }
   throw std::invalid_argument("matrixCorrelated_uubar_OO: Dminus4SeriesCoeff must be 0, 1 or 2");
}
