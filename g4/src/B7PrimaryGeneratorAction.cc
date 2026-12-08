#include "B7PrimaryGeneratorAction.hh"
#include "B7Config.hh"

#include "G4Event.hh"
#include "G4ParticleTable.hh"
#include "G4SystemOfUnits.hh"
#include "Randomize.hh"

B7PrimaryGeneratorAction::B7PrimaryGeneratorAction() {
  fGun = std::make_unique<G4ParticleGun>(1);
}

void B7PrimaryGeneratorAction::GeneratePrimaries(G4Event* event) {
  auto* table = G4ParticleTable::GetParticleTable();
  fGun->SetParticleDefinition(table->FindParticle(B7Config::particle));

  const G4double h = B7Config::halfSizeMm * mm;
  const G4double x = (2 * G4UniformRand() - 1) * h;
  const G4double y = (2 * G4UniformRand() - 1) * h;
  fGun->SetParticlePosition({x, y, B7Config::z0Mm * mm});
  fGun->SetParticleMomentumDirection(B7Config::direction.unit());

  const G4double emin = B7Config::eminMeV, emax = B7Config::emaxMeV;
  const G4double e = (emax > emin) ? emin + (emax - emin) * G4UniformRand() : emin;
  fGun->SetParticleEnergy(e * MeV);
  fGun->SetParticleTime(0);
  fGun->GeneratePrimaryVertex(event);
}
