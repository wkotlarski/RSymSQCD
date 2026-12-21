#include "models/MSSM.hpp"
#include "constants.hpp"

#include <boost/math/special_functions/pow.hpp>
#include "Li2.hpp"

#include "loop_functions.hpp"

using boost::math::pow;
// the generated virtual matrix elements call A0, B0i, ... and use the
// coefficient names unqualified
using namespace loop_functions;

double inline Power(double x, int i) {
   return pow(x, i);
}

MSSM::MSSM(MSSMParameters const& params)
   : MassTop {params.MassTop},
     MassGlu {params.MassGlu},
     MassSq {params.MassSq},
     eta {{std::sqrt(1.+pow<2>(params.delta)), 0., params.delta, params.eta_sign}},
     WidthGlu {params.WidthGlu},
     WidthSq {params.WidthSq}
   {};
