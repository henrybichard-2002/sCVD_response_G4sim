#include "B7DetectorConstruction.hh"
#include "B7Config.hh"

#include "G4Box.hh"
#include "G4LogicalVolume.hh"
#include "G4Material.hh"
#include "G4NistManager.hh"
#include "G4PVPlacement.hh"
#include "G4Region.hh"
#include "G4SubtractionSolid.hh"
#include "G4SystemOfUnits.hh"
#include "G4UserLimits.hh"

G4LogicalVolume* B7DetectorConstruction::fActiveLV = nullptr;
G4LogicalVolume* B7DetectorConstruction::fCrystalLV = nullptr;
G4double B7DetectorConstruction::fActiveFrontZmm = 0.0;

G4LogicalVolume* B7DetectorConstruction::ActiveLV() { return fActiveLV; }
G4LogicalVolume* B7DetectorConstruction::CrystalLV() { return fCrystalLV; }
G4double B7DetectorConstruction::ActiveFrontZmm() { return fActiveFrontZmm; }

namespace {

G4Material* Diamond() {
  auto* nist = G4NistManager::Instance();
  auto* mat = G4Material::GetMaterial("Diamond", false);
  if (!mat) {
    mat = new G4Material("Diamond", 3.515 * g / cm3, 1);
    mat->AddElement(nist->FindOrBuildElement("C"), 1);  // natural 12C/13C
  }
  return mat;
}

G4Material* FR4() {
  auto* nist = G4NistManager::Instance();
  auto* mat = G4Material::GetMaterial("FR4", false);
  if (!mat) {
    // Common approximation (glass-reinforced epoxy); carrier is a placeholder
    // anyway until the datasheet arrives.
    mat = new G4Material("FR4", 1.85 * g / cm3, 5);
    mat->AddElement(nist->FindOrBuildElement("Si"), 0.18);
    mat->AddElement(nist->FindOrBuildElement("O"), 0.39);
    mat->AddElement(nist->FindOrBuildElement("C"), 0.34);
    mat->AddElement(nist->FindOrBuildElement("H"), 0.06);
    mat->AddElement(nist->FindOrBuildElement("Br"), 0.03);
  }
  return mat;
}

}  // namespace

G4VPhysicalVolume* B7DetectorConstruction::Construct() {
  auto* nist = G4NistManager::Instance();

  const G4double cxy = B7Config::crystalXYmm * mm;
  const G4double ct = B7Config::crystalThickMm * mm;
  const G4double exy = B7Config::electrodeXYmm * mm;
  const G4double tAu = B7Config::electrodeAuNm * nm;
  const G4double tCr = B7Config::electrodeCrNm * nm;
  const G4double dFront = B7Config::deadFrontUm * um;
  const G4double dBack = B7Config::deadBackUm * um;
  const G4double dLat = B7Config::deadLateralUm * um;
  const G4double carrierT = B7Config::carrierThickMm * mm;
  const G4double wallF = B7Config::frontWallMm * mm;
  const G4double wallS = B7Config::sideWallMm * mm;
  const G4double wallB = B7Config::backWallMm * mm;
  const G4double gap = B7Config::innerGapMm * mm;
  const G4double windowT = B7Config::windowThickUm * um;

  auto* worldMat = nist->FindOrBuildMaterial(B7Config::worldMat);
  auto* al = nist->FindOrBuildMaterial("G4_Al");
  auto* au = nist->FindOrBuildMaterial("G4_Au");
  auto* cr = nist->FindOrBuildMaterial("G4_Cr");
  auto* carrierMat = (B7Config::carrierMat == "alumina")
                         ? nist->FindOrBuildMaterial("G4_ALUMINUM_OXIDE")
                         : FR4();

  // Stack along z, crystal centre at origin, beam from -z:
  //   front wall | gap | Au | Cr | crystal | Cr | Au | carrier | gap' | back wall
  const G4double elecT = tAu + tCr;
  const G4double carrierXY = cxy + 5.0 * mm;  // carrier larger than crystal
  const G4double interiorXY = carrierXY + 4.0 * mm;
  const G4double zFrontElec = -ct / 2 - elecT;        // front face of front electrode
  const G4double zWallFinner = zFrontElec - gap;      // inner surface of front wall
  const G4double zBackCarrier = ct / 2 + elecT + carrierT;
  const G4double zWallBinner = zBackCarrier + 2.0 * mm;
  const G4double interiorZ = zWallBinner - zWallFinner;
  const G4double housingXY = interiorXY + 2 * wallS;

  const G4double worldHalf =
      std::max({housingXY / 2 + 5 * cm, std::abs(B7Config::z0Mm * mm) + 5 * cm,
                interiorZ + wallF + wallB + 5 * cm});
  auto* worldS = new G4Box("World", worldHalf, worldHalf, worldHalf);
  auto* worldLV = new G4LogicalVolume(worldS, worldMat, "World");
  auto* worldPV = new G4PVPlacement(nullptr, {}, worldLV, "World", nullptr, false, 0);

  // Front wall, with optional window replacing it over the electrode footprint.
  auto* wallFS = new G4Box("FrontWall", housingXY / 2, housingXY / 2, wallF / 2);
  auto* wallFLV = new G4LogicalVolume(wallFS, al, "FrontWall");
  new G4PVPlacement(nullptr, {0, 0, zWallFinner - wallF / 2}, wallFLV, "FrontWall",
                    worldLV, false, 0);
  if (windowT > 0) {
    auto* holeS = new G4Box("WindowHole", exy / 2, exy / 2, wallF / 2);
    auto* holeLV = new G4LogicalVolume(holeS, worldMat, "WindowHole");
    new G4PVPlacement(nullptr, {}, holeLV, "WindowHole", wallFLV, false, 0);
    auto* winS = new G4Box("Window", exy / 2, exy / 2, windowT / 2);
    auto* winLV = new G4LogicalVolume(
        winS, nist->FindOrBuildMaterial(B7Config::windowMat), "Window");
    new G4PVPlacement(nullptr, {0, 0, -wallF / 2 + windowT / 2}, winLV, "Window",
                      holeLV, false, 0);
  }

  // Side sleeve: outer box minus through-hole.
  auto* sleeveOuter =
      new G4Box("SleeveOuter", housingXY / 2, housingXY / 2, interiorZ / 2);
  auto* sleeveInner =
      new G4Box("SleeveInner", interiorXY / 2, interiorXY / 2, interiorZ / 2 + 1 * mm);
  auto* sleeveS = new G4SubtractionSolid("Sleeve", sleeveOuter, sleeveInner);
  auto* sleeveLV = new G4LogicalVolume(sleeveS, al, "Sleeve");
  new G4PVPlacement(nullptr, {0, 0, zWallFinner + interiorZ / 2}, sleeveLV, "Sleeve",
                    worldLV, false, 0);

  // Back wall.
  auto* wallBS = new G4Box("BackWall", housingXY / 2, housingXY / 2, wallB / 2);
  auto* wallBLV = new G4LogicalVolume(wallBS, al, "BackWall");
  new G4PVPlacement(nullptr, {0, 0, zWallBinner + wallB / 2}, wallBLV, "BackWall",
                    worldLV, false, 0);

  // Electrodes: Au outermost, Cr against the crystal, both faces.
  auto* auS = new G4Box("ElecAu", exy / 2, exy / 2, tAu / 2);
  auto* crS = new G4Box("ElecCr", exy / 2, exy / 2, tCr / 2);
  auto* auLV = new G4LogicalVolume(auS, au, "ElecAu");
  auto* crLV = new G4LogicalVolume(crS, cr, "ElecCr");
  new G4PVPlacement(nullptr, {0, 0, -ct / 2 - tCr - tAu / 2}, auLV, "ElecAuF",
                    worldLV, false, 0);
  new G4PVPlacement(nullptr, {0, 0, -ct / 2 - tCr / 2}, crLV, "ElecCrF", worldLV,
                    false, 0);
  new G4PVPlacement(nullptr, {0, 0, ct / 2 + tCr / 2}, crLV, "ElecCrB", worldLV,
                    false, 1);
  new G4PVPlacement(nullptr, {0, 0, ct / 2 + tCr + tAu / 2}, auLV, "ElecAuB",
                    worldLV, false, 1);

  // Crystal with the active volume inside (dead layers subtracted).
  auto* crystalS = new G4Box("Crystal", cxy / 2, cxy / 2, ct / 2);
  fCrystalLV = new G4LogicalVolume(crystalS, Diamond(), "Crystal");
  new G4PVPlacement(nullptr, {}, fCrystalLV, "Crystal", worldLV, false, 0);

  const G4double axy = cxy - 2 * dLat;
  const G4double at = ct - dFront - dBack;
  const G4double aCenterZ = (dFront - dBack) / 2;
  auto* activeS = new G4Box("Active", axy / 2, axy / 2, at / 2);
  fActiveLV = new G4LogicalVolume(activeS, Diamond(), "Active");
  new G4PVPlacement(nullptr, {0, 0, aCenterZ}, fActiveLV, "Active", fCrystalLV,
                    false, 0);
  fActiveFrontZmm = (aCenterZ - at / 2) / mm;

  // Carrier behind the back electrode.
  auto* carrierS =
      new G4Box("Carrier", carrierXY / 2, carrierXY / 2, carrierT / 2);
  auto* carrierLV = new G4LogicalVolume(carrierS, carrierMat, "Carrier");
  new G4PVPlacement(nullptr, {0, 0, ct / 2 + elecT + carrierT / 2}, carrierLV,
                    "Carrier", worldLV, false, 0);

  // Region for the 1 um production cuts (set via /run/setCutForRegion) and
  // the step limiter.
  auto* region = new G4Region("CrystalRegion");
  region->AddRootLogicalVolume(fCrystalLV);
  auto* limits = new G4UserLimits(B7Config::stepLimitUm * um);
  fCrystalLV->SetUserLimits(limits);
  fActiveLV->SetUserLimits(limits);

  return worldPV;
}
