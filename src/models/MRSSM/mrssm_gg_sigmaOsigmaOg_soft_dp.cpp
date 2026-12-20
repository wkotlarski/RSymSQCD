double MRSSM::matrixSoft_gg_sigmaOsigmaOg_dp(const double alphas, const double S, const double th) const {
   const double b = std::sqrt(1. - 4.*pow<2>(MasssigmaO)/S);
   const double cth = std::cos(th);
   const double res = (27*(6 + pow<2>(b) + pow<2>(b)*cos(2*th))*(8 - 16*pow<2>(b) + 11*pow<4>(b) - 4*pow<4>(b)*cos(2*th) + pow<4>(b)*cos(4*th)))/(32.*pow<2>(-1 + pow<2>(b)*pow<2>(cth))*pow<2>(pi));
   return pow<3>(alphas*pi)*res;
}