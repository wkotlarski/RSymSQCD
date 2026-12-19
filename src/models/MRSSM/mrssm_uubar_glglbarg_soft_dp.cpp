double MRSSM::matrixSoft_uubar_glglbarg_dp(const double alphas, const double S, const double th) const {
   const double b = std::sqrt(1. - 4.*pow<2>(MassGlu)/S);
   const double cth = std::cos(th);
   const double MassSq2 = pow<2>(MassSq);
   const double res = (-256*(-144*pow<6>(b)*pow<6>(cth)*pow<4>(S) + pow<2>(4*MassSq2 + S + pow<2>(b)*S)*(144*(-2 + pow<2>(b))*pow<2>(MassSq2) + 72*pow<2>(b)*(-2 + pow<2>(b))*MassSq2*S + (-14 - 9*pow<2>(b) - 18*pow<4>(b) + 9*pow<6>(b))*pow<2>(S)) + 8*pow<4>(b)*pow<4>(cth)*pow<2>(S)*(144*pow<2>(MassSq2) + (-16 + 27*pow<2>(b) + 9*pow<4>(b))*pow<2>(S) + 36*MassSq2*(S + 2*pow<2>(b)*S)) - pow<2>(b)*pow<2>(cth)*(2304*pow<4>(MassSq2) + 32*(-20 + 63*pow<2>(b) + 27*pow<4>(b))*pow<2>(MassSq2)*pow<2>(S) + 8*(-105 - 4*pow<2>(b) + 99*pow<4>(b) + 18*pow<6>(b))*MassSq2*pow<3>(S) + (-33 - 210*pow<2>(b) + 32*pow<4>(b) + 90*pow<6>(b) + 9*pow<8>(b))*pow<4>(S) + 1152*pow<3>(MassSq2)*(S + 2*pow<2>(b)*S))))/(81.*pow<2>(pi)*pow<2>(4*MassSq2 + S + pow<2>(b)*S - 2*b*cth*S)*pow<2>(4*MassSq2 + S + pow<2>(b)*S + 2*b*cth*S));
   return pow<3>(alphas*pi)*res;
}