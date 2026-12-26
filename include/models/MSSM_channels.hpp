#ifndef MSSM_CHANNELS_H_
#define MSSM_CHANNELS_H_

#include "channel_lists.hpp"
#include "models/MSSM.hpp"
#include "nlo_channel.hpp"

#include <vector>

// pair production processes of the MSSM with degenerate squarks (squark + gluino:
// squark_gluino_nlo in main.cpp)
enum class MSSMPairProcess {
   suLsuLdagger, ///< pp -> suL suL*
   sqsqdagger,   ///< pp -> squark antisquark, summed over flavours and chiralities
   sqsq,         ///< pp -> squark squark + antisquark antisquark
   suLsuR,       ///< pp -> suL suR from u u and g u
   susu,         ///< pp -> suL suL, suR suR, suL suR from u u, g u
   glgl          ///< pp -> gluino pair
};

// the partonic channels of a process; n_squark_flavours (1 to 5) final-state
// squark flavours d, u, s, c, b in this order, the initial state has all five
// quark flavours
std::vector<NLOChannel<MSSM>> mssm_channels(MSSMPairProcess, int n_squark_flavours);

// squark + gluino at LO (at NLO: squark_gluino_channels in channel_lists.hpp)
std::vector<NLOChannel<MSSM>> mssm_squark_gluino_lo();

// the matrix elements for squark_gluino_channels
SquarkGluinoMEs<MSSM> mssm_squark_gluino_mes();

#endif // MSSM_CHANNELS_H_
