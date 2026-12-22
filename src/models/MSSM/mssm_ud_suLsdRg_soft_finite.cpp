double MSSM::matrixSoft_ud_suLsdRg_finite(const double alphas, const double S, const double th, const double dS, const double mu) const {
   const double b = std::sqrt(1. - 4.*pow<2>(MassSq)/S);
   const double lndS = std::log(dS);
   const double cth = std::cos(th);
   const double MassGlu2 = pow<2>(MassGlu);
   const double mu2 = pow<2>(mu);
   const double res = (16*pow<2>(S)*(-pow<2>(b) + pow<2>(b)*cos(2*th))*(4*(1 + pow<2>(b))*polylogarithm::Li2((2*b)/(1 + b)) + 4*b*(-7*polylogarithm::Li2((b*(1 + cth))/(-1 + b)) + polylogarithm::Li2((b - b*cth)/(-1 + b)) - polylogarithm::Li2((b*(1 + cth))/(-1 + b*cth)) + 7*polylogarithm::Li2((b*(-1 + cth))/(1 + b*cth))) + 8*b*lndS*(4 - 4*lndS + 3*log(1 - pow<2>(b))) + 4*(4 + (1 + pow<2>(b))*lndS)*log(-1 + 2/(1 + b)) + (1 + 6*b + pow<2>(b))*pow<2>(log(-1 + 2/(1 + b))) + 4*(1 + pow<2>(b))*atanh(b)*log(mu2/S) + 2*b*(pow<2>(log((-1 + b)/(-1 + b*cth))) - 7*pow<2>(log((1 - b)/(1 + b*cth))) + 8*log(S/mu2) + 2*log((1 - b*cth)/pow<7>(1 + b*cth))*log((pow<2>(dS)*S)/mu2) + 2*log(mu2/S)*(-3*log(1 - pow<2>(b)) + 2*log((pow<4>(dS)*S)/mu2)))))/(27.*b*pow<2>(pi)*pow<2>(4*MassGlu2 + S + pow<2>(b)*S - 2*b*cth*S));
   return pow<3>(alphas*pi)*res;
}