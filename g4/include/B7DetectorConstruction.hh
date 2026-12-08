#ifndef B7DetectorConstruction_hh
#define B7DetectorConstruction_hh

#include "G4VUserDetectorConstruction.hh"
#include "globals.hh"

class G4LogicalVolume;

// Geometry from B7Config: diamond crystal with Au/Cr electrodes on an FR4 or
// alumina carrier inside an aluminium housing (front wall + side sleeve +
// back wall), optional window replacing the front wall over the electrode
// footprint. Crystal centre at the origin; beam travels +z, front face at
// z = -thickness/2. The interior is world material (air by default).
class B7DetectorConstruction : public G4VUserDetectorConstruction {
 public:
  G4VPhysicalVolume* Construct() override;

  // Read-only after Construct(); shared by all threads.
  static G4LogicalVolume* ActiveLV();
  static G4LogicalVolume* CrystalLV();
  static G4double ActiveFrontZmm();

 private:
  static G4LogicalVolume* fActiveLV;
  static G4LogicalVolume* fCrystalLV;
  static G4double fActiveFrontZmm;
};

#endif
