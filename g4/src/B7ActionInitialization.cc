#include "B7ActionInitialization.hh"
#include "B7EventAction.hh"
#include "B7PrimaryGeneratorAction.hh"
#include "B7RunAction.hh"
#include "B7SteppingAction.hh"

void B7ActionInitialization::BuildForMaster() const {
  SetUserAction(new B7RunAction);
}

void B7ActionInitialization::Build() const {
  SetUserAction(new B7PrimaryGeneratorAction);
  auto* run = new B7RunAction;
  SetUserAction(run);
  auto* event = new B7EventAction(run);
  SetUserAction(event);
  SetUserAction(new B7SteppingAction(event));
}
