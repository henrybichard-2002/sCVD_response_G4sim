#include "B7SteppingAction.hh"
#include "B7DetectorConstruction.hh"
#include "B7EventAction.hh"
#include "B7EventRecord.hh"

#include "G4Ions.hh"
#include "G4Step.hh"
#include "G4SystemOfUnits.hh"
#include "G4Track.hh"
#include "G4VProcess.hh"

void B7SteppingAction::UserSteppingAction(const G4Step* step) {
  auto* activeLV = B7DetectorConstruction::ActiveLV();
  auto* crystalLV = B7DetectorConstruction::CrystalLV();
  auto* preVol = step->GetPreStepPoint()->GetTouchableHandle()->GetVolume();
  if (!preVol) return;
  auto* preLV = preVol->GetLogicalVolume();

  if (preLV == activeLV) {
    const G4double edep = step->GetTotalEnergyDeposit();
    if (edep > 0) {
      const G4double z = 0.5 * (step->GetPreStepPoint()->GetPosition().z() +
                                step->GetPostStepPoint()->GetPosition().z());
      fEvent->AddEdep(edep, z);
    }
    const auto* post = step->GetPostStepPoint();
    if (post->GetStepStatus() == fGeomBoundary &&
        step->GetTrack()->GetDefinition()->GetPDGCharge() != 0 &&
        post->GetKineticEnergy() > 0) {
      auto* postVol = post->GetTouchableHandle()->GetVolume();
      if (!postVol || postVol->GetLogicalVolume() != activeLV) fEvent->SetEscape();
    }
  }

  // Channel tag from the primary's first interaction in the crystal.
  if (fEvent->HasTag() || step->GetTrack()->GetParentID() != 0) return;
  if (preLV != activeLV && preLV != crystalLV) return;
  const auto* proc = step->GetPostStepPoint()->GetProcessDefinedStep();
  if (!proc) return;
  const G4String& name = proc->GetProcessName();

  if (proc->GetProcessType() == fHadronic) {
    if (name == "hadElastic") {
      fEvent->SetTag(kElastic);
      return;
    }
    int nAlpha = 0, nBe9gs = 0, nBe9x = 0, nP = 0, nD = 0;
    for (const auto* t : *step->GetSecondaryInCurrentStep()) {
      switch (t->GetDefinition()->GetPDGEncoding()) {
        case 1000020040:
          ++nAlpha;
          break;
        case 1000040090: {
          const auto* ion = dynamic_cast<const G4Ions*>(t->GetDefinition());
          if (ion && ion->GetExcitationEnergy() > 1 * keV)
            ++nBe9x;
          else
            ++nBe9gs;
          break;
        }
        case 2212:
          ++nP;
          break;
        case 1000010020:
          ++nD;
          break;
        default:
          break;
      }
    }
    std::int16_t tag = kOtherHad;
    if (nAlpha >= 3 || nBe9x > 0)
      tag = kN3Alpha;  // 12C(n,n')3a or a + 9Be* (breaks up to n + 2a)
    else if (nAlpha == 1 && nBe9gs == 1)
      tag = kNAlpha0;
    else if (nAlpha >= 1)
      tag = kN3Alpha;
    else if (nP > 0)
      tag = kNP;
    else if (nD > 0)
      tag = kND;
    fEvent->SetTag(tag);
  } else if (name == "compt" || name == "phot" || name == "conv") {
    fEvent->SetTag(kPhotonEM);
  }
}
