#ifndef B7EventRecord_hh
#define B7EventRecord_hh

#include <cstdint>

// Packed per-event record, 20 bytes, little-endian ("b7events-v1").
// Channel tags: see enum below; flags: bit0 = a charged product escaped the
// active volume.
#pragma pack(push, 1)
struct B7EventRecord {
  float edep_kev;
  float einc_kev;
  float depth_um;   // energy-weighted mean depth from the active front face
  float time_ns;    // primary vertex time (0 in grid mode)
  std::int16_t channel;
  std::int16_t flags;
};
#pragma pack(pop)

static_assert(sizeof(B7EventRecord) == 20, "record layout");

enum B7Channel : std::int16_t {
  kNone = 0,
  kElastic = 1,       // 12C/13C recoil
  kNAlpha0 = 2,       // alpha + 9Be(gs)
  kN3Alpha = 3,       // n + 3 alpha, via 9Be* or 12C(n,n')3alpha
  kNP = 4,
  kND = 5,
  kOtherHad = 6,
  kPhotonEM = 7,      // photon-induced electron (compt/phot/conv)
};

#endif
