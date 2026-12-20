double MRSSM::matrixSoft_uubar_sigmaOsigmaOg_sp(const double alphas, const double S, const double th, const double dS, const double mu) const {
   const double b = std::sqrt(1. - 4.*pow<2>(MasssigmaO)/S);
   const double lndS = std::log(dS);
   const double cth = std::cos(th);
   const double mu2 = pow<2>(mu);
   const double res = (2*(-pow<2>(b) + pow<2>(b)*cos(2*th))*(18*(1 + pow<2>(b))*atanh(b) + b*(-36 + 32*lndS + 9*log(pow<2>(-1 + pow<2>(b)*pow<2>(cth))/pow<2>(-1 + pow<2>(b))) - 16*log(mu2/S))))/(9.*b*pow<2>(pi));
   return pow<3>(alphas*pi)*res;
}