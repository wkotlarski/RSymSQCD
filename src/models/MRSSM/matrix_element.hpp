#ifndef MRSSM_MATRIX_ELEMENT_H_
#define MRSSM_MATRIX_ELEMENT_H_

// Included in front of each generated MRSSM matrix element listed in
// matrix_elements.cmake (src/models/MRSSM/mrssm_*.cpp, which have no includes
// of their own) by the build.

#include "models/MRSSM.hpp"
#include "constants.hpp"

#include <boost/math/special_functions/pow.hpp>
#include "spdlog/spdlog.h"

#include "Li2.hpp"
#include "loop_functions.hpp"

#include <array>
#include <cmath>
#include <stdexcept>

using boost::math::pow;
// the generated virtual matrix elements call A0, B0i, ... and use the
// coefficient names unqualified
using namespace loop_functions;

#endif // MRSSM_MATRIX_ELEMENT_H_
