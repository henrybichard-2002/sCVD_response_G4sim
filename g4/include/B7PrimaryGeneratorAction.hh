#ifndef B7PrimaryGeneratorAction_hh
#define B7PrimaryGeneratorAction_hh

#include "G4ParticleGun.hh"
#include "G4VUserPrimaryGeneratorAction.hh"

#include <memory>

// Grid mode: one particle type, energy uniform in [emin, emax], parallel beam
// from a square plane at z0 covering the housing footprint plus margin.
// (Field mode is added in Task 8.)
class B7PrimaryGeneratorAction : public G4VUserPrimaryGeneratorAction {
 public:
  B7PrimaryGeneratorAction();
  void GeneratePrimaries(G4Event* event) override;

 private:
  std::unique_ptr<G4ParticleGun> fGun;
};

#endif
