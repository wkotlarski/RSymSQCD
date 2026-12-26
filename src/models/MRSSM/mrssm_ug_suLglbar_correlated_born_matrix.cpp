std::array<double, 3> MRSSM::matrixCorrelated_ug_suLglbar(const double alphas, const double S, const double T, const int Dminus4SeriesCoeff) const {
   const double MassGlu2 = pow<2>(MassGlu);
   const double MassSq2 = pow<2>(MassSq);
   const double f = pow<2>(alphas*pi);
   if (Dminus4SeriesCoeff == 0) {
      return {f*((8*(4*(MassGlu2*MassGlu2) + 9*(S*S) + 9*S*T + 4*(T*T) - MassGlu2*(9*S + 8*T))*(pow<3>(MassGlu2) - MassGlu2*MassGlu2*(2*MassSq2 + 2*S + T) + MassGlu2*(2*(MassSq2*MassSq2) + pow<2>(S + T)) - T*(2*(MassSq2*MassSq2) - 2*MassSq2*(S + T) + pow<2>(S + T))))/(9.*S*pow<2>(MassGlu2 - T)*pow<2>(-MassGlu2 + S + T))),
              f*((-2*(8*(MassGlu2*MassGlu2) + 9*(S*S) + 18*S*T + 8*(T*T) - 2*MassGlu2*(9*S + 8*T))*(pow<3>(MassGlu2) - MassGlu2*MassGlu2*(2*MassSq2 + 2*S + T) + MassGlu2*(2*(MassSq2*MassSq2) + pow<2>(S + T)) - T*(2*(MassSq2*MassSq2) - 2*MassSq2*(S + T) + pow<2>(S + T))))/(3.*S*pow<2>(MassGlu2 - T)*pow<2>(-MassGlu2 + S + T))),
              f*((-2*(MassGlu2*MassGlu2 - 18*(S*S) + 2*MassGlu2*(9*S - T) - 18*S*T + T*T)*(pow<3>(MassGlu2) - MassGlu2*MassGlu2*(2*MassSq2 + 2*S + T) + MassGlu2*(2*(MassSq2*MassSq2) + pow<2>(S + T)) - T*(2*(MassSq2*MassSq2) - 2*MassSq2*(S + T) + pow<2>(S + T))))/(27.*S*pow<2>(MassGlu2 - T)*pow<2>(-MassGlu2 + S + T)))};
   }
   if (Dminus4SeriesCoeff == 1) {
      return {0., 0., 0.};
   }
   if (Dminus4SeriesCoeff == 2) {
      return {0., 0., 0.};
   }
   throw std::invalid_argument("matrixCorrelated_ug_suLglbar: Dminus4SeriesCoeff must be 0, 1 or 2");
}

double MRSSM::matrixPolarisation_ug_suLglbar(const double S, const double T, const int leg) const {
   const double MassGlu2 = pow<2>(MassGlu);
   const double MassSq2 = pow<2>(MassSq);
   if (leg == 1) {
      return (-2*(MassGlu2 - MassSq2)*(MassGlu2*(MassSq2 - T) + T*(-MassSq2 + S + T)))/(pow<3>(MassGlu2) - MassGlu2*MassGlu2*(2*MassSq2 + 2*S + T) + MassGlu2*(2*(MassSq2*MassSq2) + pow<2>(S + T)) - T*(2*(MassSq2*MassSq2) - 2*MassSq2*(S + T) + pow<2>(S + T)));
   }
   throw std::invalid_argument("matrixPolarisation_ug_suLglbar: not a gluon");
}
