#ifndef B7EventAction_hh
#define B7EventAction_hh

#include "B7EventRecord.hh"
#include "G4UserEventAction.hh"
#include "globals.hh"

class B7RunAction;

class B7EventAction : public G4UserEventAction {
 public:
  explicit B7EventAction(B7RunAction* runAction) : fRun(runAction) {}

  void BeginOfEventAction(const G4Event*) override;
  void EndOfEventAction(const G4Event*) override;

  void AddEdep(G4double edep, G4double zGlobal) {
    fEdep += edep;
    fEdepZ += edep * zGlobal;
  }
  void SetEscape() { fEscape = true; }
  bool HasTag() const { return fChannel != kNone; }
  void SetTag(std::int16_t tag) { fChannel = tag; }

 private:
  B7RunAction* fRun;
  G4double fEdep = 0, fEdepZ = 0;
  bool fEscape = false;
  std::int16_t fChannel = kNone;
};

#endif
