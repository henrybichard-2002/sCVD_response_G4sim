#ifndef B7SteppingAction_hh
#define B7SteppingAction_hh

#include "G4UserSteppingAction.hh"

class B7EventAction;

// Accumulates the deposit in the active volume, flags escaping charged
// products, and tags the channel from the secondaries of the primary's first
// interaction in the crystal.
class B7SteppingAction : public G4UserSteppingAction {
 public:
  explicit B7SteppingAction(B7EventAction* eventAction) : fEvent(eventAction) {}
  void UserSteppingAction(const G4Step* step) override;

 private:
  B7EventAction* fEvent;
};

#endif
