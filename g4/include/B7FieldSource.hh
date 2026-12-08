#ifndef B7FieldSource_hh
#define B7FieldSource_hh

#include "G4ThreeVector.hh"
#include "globals.hh"

#include <vector>

// Field-mode components parsed from B7Config::fieldComponents. Each has a
// tabulated energy CDF (inverse-transform sampled) and either the grid
// source plane ("parallel") or isotropic emission from a box ("iso_box").
struct B7FieldComponent {
  G4String name;
  G4String particle;
  G4double rate_hz = 0;
  std::vector<G4double> e_mev;  // ascending
  std::vector<G4double> cdf;    // ascending, last = 1
  bool parallel = true;
  G4ThreeVector boxCenterMm, boxHalfMm;

  G4double SampleEnergyMeV() const;
};

class B7FieldSource {
 public:
  // Parses B7Config::fieldComponents once per thread on first use.
  static const B7FieldSource& Instance();

  const std::vector<B7FieldComponent>& Components() const { return fComps; }
  const B7FieldComponent& Pick() const;  // proportional to rate

  // Component index chosen for the current event on this thread, for the
  // event record (flags bits 8..14).
  static thread_local int lastComponent;

 private:
  B7FieldSource();
  std::vector<B7FieldComponent> fComps;
  std::vector<G4double> fRateCdf;
};

#endif
