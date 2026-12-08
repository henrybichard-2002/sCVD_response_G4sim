#ifndef B7ActionInitialization_hh
#define B7ActionInitialization_hh

#include "G4VUserActionInitialization.hh"

class B7ActionInitialization : public G4VUserActionInitialization {
 public:
  void BuildForMaster() const override;
  void Build() const override;
};

#endif
