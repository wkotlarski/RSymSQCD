std::array<double, 3> MSSM::matrixCorrelated_uu_suLsuL(const double alphas, const double S, const double T, const int Dminus4SeriesCoeff) const {
   const double MassGlu2 = pow<2>(MassGlu);
   const double MassSq2 = pow<2>(MassSq);
   const double f = pow<2>(alphas*pi);
   if (Dminus4SeriesCoeff == 0) {
      return {f*((16*MassGlu2*S*(4*(MassGlu2*MassGlu2) + 12*(MassSq2*MassSq2) + 3*(S*S) + MassGlu2*(-8*MassSq2 + 4*S) + 8*S*T + 8*(T*T) - 4*MassSq2*(3*S + 4*T)))/(27.*pow<2>(MassGlu2 - T)*pow<2>(MassGlu2 - 2*MassSq2 + S + T))),
              f*((16*MassGlu2*S*(4*(MassGlu2*MassGlu2) - 12*(MassSq2*MassSq2) - 3*(S*S) + MassGlu2*(-8*MassSq2 + 4*S) - 16*S*T - 16*(T*T) + 4*MassSq2*(3*S + 8*T)))/(81.*pow<2>(MassGlu2 - T)*pow<2>(MassGlu2 - 2*MassSq2 + S + T))),
              f*((-8*MassGlu2*S*(20*(MassGlu2*MassGlu2) - 12*(MassSq2*MassSq2) - 3*(S*S) - 8*S*T + 16*(T*T) + 4*MassSq2*(3*S + 4*T) + MassGlu2*(8*MassSq2 - 4*(S + 12*T))))/(81.*pow<2>(MassGlu2 - T)*pow<2>(MassGlu2 - 2*MassSq2 + S + T)))};
   }
   if (Dminus4SeriesCoeff == 1) {
      return {0., 0., 0.};
   }
   if (Dminus4SeriesCoeff == 2) {
      return {0., 0., 0.};
   }
   throw std::invalid_argument("matrixCorrelated_uu_suLsuL: Dminus4SeriesCoeff must be 0, 1 or 2");
}
