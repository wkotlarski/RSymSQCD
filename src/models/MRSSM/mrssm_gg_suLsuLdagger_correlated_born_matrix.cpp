std::array<double, 3> MRSSM::matrixCorrelated_gg_suLsuLdagger(const double alphas, const double S, const double T, const int Dminus4SeriesCoeff) const {
   const double MassSq2 = pow<2>(MassSq);
   const double f = pow<2>(alphas*pi);
   if (Dminus4SeriesCoeff == 0) {
      return {f*((2*(9*(MassSq2*MassSq2) + 4*(S*S) + 9*S*T + 9*(T*T) - 9*MassSq2*(S + 2*T))*(pow<4>(MassSq2) - 4*pow<3>(MassSq2)*T - 4*MassSq2*(T*T)*(S + T) + T*T*pow<2>(S + T) + MassSq2*MassSq2*(S*S + 2*S*T + 6*(T*T))))/(3.*(S*S)*pow<2>(MassSq2 - T)*pow<2>(-MassSq2 + S + T))),
              f*((-9*(2*(MassSq2*MassSq2) + S*S + 2*S*T + 2*(T*T) - 2*MassSq2*(S + 2*T))*(pow<4>(MassSq2) - 4*pow<3>(MassSq2)*T - 4*MassSq2*(T*T)*(S + T) + T*T*pow<2>(S + T) + MassSq2*MassSq2*(S*S + 2*S*T + 6*(T*T))))/(2.*(S*S)*pow<2>(MassSq2 - T)*pow<2>(-MassSq2 + S + T))),
              f*(-1/2.*((9*(MassSq2*MassSq2) + 8*(S*S) + 18*S*T + 9*(T*T) - 18*MassSq2*(S + T))*(pow<4>(MassSq2) - 4*pow<3>(MassSq2)*T - 4*MassSq2*(T*T)*(S + T) + T*T*pow<2>(S + T) + MassSq2*MassSq2*(S*S + 2*S*T + 6*(T*T))))/(S*S*pow<2>(MassSq2 - T)*pow<2>(-MassSq2 + S + T)))};
   }
   if (Dminus4SeriesCoeff == 1) {
      return {0., 0., 0.};
   }
   if (Dminus4SeriesCoeff == 2) {
      return {0., 0., 0.};
   }
   throw std::invalid_argument("matrixCorrelated_gg_suLsuLdagger: Dminus4SeriesCoeff must be 0, 1 or 2");
}

double MRSSM::matrixPolarisation_gg_suLsuLdagger(const double S, const double T, const int leg) const {
   const double MassSq2 = pow<2>(MassSq);
   if (leg == 0) {
      return (2*S*(pow<3>(MassSq2) - 2*(MassSq2*MassSq2)*T + MassSq2*T*(S + T)))/(pow<4>(MassSq2) - 4*pow<3>(MassSq2)*T - 4*MassSq2*(T*T)*(S + T) + T*T*pow<2>(S + T) + MassSq2*MassSq2*(S*S + 2*S*T + 6*(T*T)));
   }
   if (leg == 1) {
      return (2*S*(pow<3>(MassSq2) - 2*(MassSq2*MassSq2)*T + MassSq2*T*(S + T)))/(pow<4>(MassSq2) - 4*pow<3>(MassSq2)*T - 4*MassSq2*(T*T)*(S + T) + T*T*pow<2>(S + T) + MassSq2*MassSq2*(S*S + 2*S*T + 6*(T*T)));
   }
   throw std::invalid_argument("matrixPolarisation_gg_suLsuLdagger: not a gluon");
}
