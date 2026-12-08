#include "B7EventAction.hh"
#include "B7DetectorConstruction.hh"
#include "B7FieldSource.hh"
#include "B7RunAction.hh"

#include "G4Event.hh"
#include "G4PrimaryParticle.hh"
#include "G4PrimaryVertex.hh"
#include "G4SystemOfUnits.hh"

void B7EventAction::BeginOfEventAction(const G4Event*) {
  fEdep = 0;
  fEdepZ = 0;
  fEscape = false;
  fChannel = kNone;
}

void B7EventAction::EndOfEventAction(const G4Event* event) {
  if (fEdep <= 0) return;
  const auto* vertex = event->GetPrimaryVertex(0);
  const auto* primary = vertex->GetPrimary(0);

  const G4double meanZmm = (fEdepZ / fEdep) / mm;
  B7EventRecord rec;
  rec.edep_kev = static_cast<float>(fEdep / keV);
  rec.einc_kev = static_cast<float>(primary->GetKineticEnergy() / keV);
  rec.depth_um =
      static_cast<float>((meanZmm - B7DetectorConstruction::ActiveFrontZmm()) * 1e3);
  rec.time_ns = static_cast<float>(vertex->GetT0() / ns);
  rec.channel = fChannel;
  rec.flags = fEscape ? 1 : 0;
  // Field mode: component index in bits 8..14 (0 means "not field mode").
  if (B7FieldSource::lastComponent >= 0) {
    rec.flags |= static_cast<std::int16_t>(
        ((B7FieldSource::lastComponent + 1) & 0x7F) << 8);
  }
  fRun->Append(rec);
}
