#include "B7PrimaryGeneratorAction.hh"
#include "B7Config.hh"
#include "B7FieldSource.hh"

#include "G4Event.hh"
#include "G4ParticleTable.hh"
#include "G4SystemOfUnits.hh"
#include "Randomize.hh"

B7PrimaryGeneratorAction::B7PrimaryGeneratorAction() {
  fGun = std::make_unique<G4ParticleGun>(1);
}

void B7PrimaryGeneratorAction::GeneratePrimaries(G4Event* event) {
  auto* table = G4ParticleTable::GetParticleTable();

  if (B7Config::mode == "field") {
    const auto& comp = B7FieldSource::Instance().Pick();
    fGun->SetParticleDefinition(table->FindParticle(comp.particle));
    if (comp.parallel) {
      const G4double h = B7Config::halfSizeMm * mm;
      fGun->SetParticlePosition({(2 * G4UniformRand() - 1) * h,
                                 (2 * G4UniformRand() - 1) * h,
                                 B7Config::z0Mm * mm});
      fGun->SetParticleMomentumDirection(B7Config::direction.unit());
    } else {
      const auto& c = comp.boxCenterMm;
      const auto& hb = comp.boxHalfMm;
      fGun->SetParticlePosition(
          {(c.x() + (2 * G4UniformRand() - 1) * hb.x()) * mm,
           (c.y() + (2 * G4UniformRand() - 1) * hb.y()) * mm,
           (c.z() + (2 * G4UniformRand() - 1) * hb.z()) * mm});
      const G4double ct = 2 * G4UniformRand() - 1;
      const G4double st = std::sqrt(1 - ct * ct);
      const G4double phi = CLHEP::twopi * G4UniformRand();
      fGun->SetParticleMomentumDirection(
          {st * std::cos(phi), st * std::sin(phi), ct});
    }
    fGun->SetParticleEnergy(comp.SampleEnergyMeV() * MeV);
    // A Poisson process conditioned on the event count has independent
    // uniform arrival times over the live time.
    fGun->SetParticleTime(G4UniformRand() * B7Config::liveTimeS * second);
    fGun->GeneratePrimaryVertex(event);
    return;
  }

  B7FieldSource::lastComponent = -1;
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
