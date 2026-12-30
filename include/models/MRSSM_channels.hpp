#ifndef MRSSM_CHANNELS_H_
#define MRSSM_CHANNELS_H_

#include "models/MRSSM.hpp"
#include "nlo_channel.hpp"

#include <vector>

// pair production processes of the MRSSM with degenerate squarks (squark +
// gluino and sigma_O pairs: squark_gluino_nlo and sgluon_pair_* in main.cpp)
enum class MRSSMPairProcess {
   suLsuR,       ///< pp -> suL suR from u u and g u
   sqLsqR,       ///< pp -> sqL sqR, summed over flavours
   sqLsqR_w_cc,  ///< pp -> sqL sqR + the charge conjugate
   suLsuLdagger, ///< pp -> suL suL*
   sqsqdagger,   ///< pp -> squark antisquark, summed over flavours and
                 ///< chiralities
   glglbar       ///< pp -> Dirac gluino pair
};

// the partonic channels of a process at NLO (nlo) or LO (the Born channels,
// with their LO names); n_squark_flavours (1 to 5) final-state squark flavours
// d, u, s, c, b in this order (sqLsqR, sqsqdagger), the initial state has all
// five quark flavours
std::vector<NLOChannel<MRSSM>> mrssm_channels(MRSSMPairProcess, bool nlo,
                                              int n_squark_flavours);

// squark + gluino at LO (at NLO: squark_gluino_channels in channel_lists.hpp)
std::vector<NLOChannel<MRSSM>> mrssm_squark_gluino_lo(int n_squark_flavours);

#endif // MRSSM_CHANNELS_H_
