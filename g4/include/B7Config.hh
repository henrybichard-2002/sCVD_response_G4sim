#ifndef B7Config_hh
#define B7Config_hh

#include "G4ThreeVector.hh"
#include "globals.hh"
#include <memory>
#include <vector>

class G4GenericMessenger;

// All run-time parameters, set from UI commands (/b7/...) that the Python
// driver generates from the YAML configs. Values are plain numbers in fixed
// units (mm, um, nm, MeV) so macros carry no unit tokens. Statics are written
// once before /run/initialize and read-only during the run, so worker threads
// may read them without locking.
class B7Config {
 public:
  B7Config();  // construct once in main(); registers the messenger
  ~B7Config();

  // --- geometry (defaults mirror config/detector/b7_placeholder.yaml) ---
  static G4double crystalXYmm;
  static G4double crystalThickMm;
  static G4double electrodeXYmm;
  static G4double electrodeAuNm;
  static G4double electrodeCrNm;
  static G4double deadFrontUm;
  static G4double deadBackUm;
  static G4double deadLateralUm;
  static G4String carrierMat;      // FR4 | alumina
  static G4double carrierThickMm;
  static G4double frontWallMm;
  static G4double sideWallMm;
  static G4double backWallMm;
  static G4double innerGapMm;
  static G4String windowMat;       // NIST name; used only if windowThickUm > 0
  static G4double windowThickUm;
  static G4String worldMat;        // G4_AIR | G4_Galactic
  static G4double stepLimitUm;

  // --- source ---
  static G4String mode;            // grid | field
  static G4String particle;        // neutron | gamma
  static G4double eminMeV;         // uniform sampling in [emin, emax]
  static G4double emaxMeV;         //   (emin == emax -> fixed energy)
  static G4double halfSizeMm;      // half-side of the square source plane
  static G4double z0Mm;            // source plane z (crystal centre is z = 0)
  static G4ThreeVector direction;

  // --- field mode ---
  // One component per /b7/field/addComponent call, spec string:
  //   name|particle|rate_hz|cdf_table_path|geom
  // geom: "parallel" (grid-style plane) or "iso_box:cx,cy,cz,hx,hy,hz" (mm,
  // isotropic emission from a box region). The CDF table holds ascending
  // rows "e_mev cdf" for inverse-transform sampling.
  static std::vector<G4String> fieldComponents;
  static G4double liveTimeS;

  // --- output ---
  static G4String outputDir;
  static G4String prefix;

  static G4double BeamAreaCm2();
  static G4String GeometryHash();  // FNV-1a 64-bit over all geometry params

  void AddFieldComponent(G4String spec) { fieldComponents.push_back(spec); }

 private:
  std::unique_ptr<G4GenericMessenger> fDetMsg, fGunMsg, fOutMsg;
};

#endif
