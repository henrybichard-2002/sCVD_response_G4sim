#include "B7Config.hh"

#include "G4GenericMessenger.hh"
#include <cstdint>
#include <sstream>
#include <iomanip>

// Defaults mirror config/detector/b7_placeholder.yaml.
G4double B7Config::crystalXYmm = 4.5;
G4double B7Config::crystalThickMm = 0.5;
G4double B7Config::electrodeXYmm = 4.0;
G4double B7Config::electrodeAuNm = 100.0;
G4double B7Config::electrodeCrNm = 50.0;
G4double B7Config::deadFrontUm = 0.0;
G4double B7Config::deadBackUm = 0.0;
G4double B7Config::deadLateralUm = 0.0;
G4String B7Config::carrierMat = "FR4";
G4double B7Config::carrierThickMm = 1.6;
G4double B7Config::frontWallMm = 1.0;
G4double B7Config::sideWallMm = 2.0;
G4double B7Config::backWallMm = 2.0;
G4double B7Config::innerGapMm = 2.0;
G4String B7Config::windowMat = "G4_MYLAR";
G4double B7Config::windowThickUm = 0.0;
G4String B7Config::worldMat = "G4_AIR";
G4double B7Config::stepLimitUm = 5.0;

G4String B7Config::mode = "grid";
G4String B7Config::particle = "neutron";
G4double B7Config::eminMeV = 14.0;
G4double B7Config::emaxMeV = 14.0;
G4double B7Config::halfSizeMm = 8.0;
G4double B7Config::z0Mm = -50.0;
G4ThreeVector B7Config::direction = G4ThreeVector(0, 0, 1);

std::vector<G4String> B7Config::fieldComponents;
G4double B7Config::liveTimeS = 1.0;

G4String B7Config::outputDir = ".";
G4String B7Config::prefix = "events";

B7Config::B7Config() {
  fDetMsg = std::make_unique<G4GenericMessenger>(this, "/b7/det/",
                                                 "Detector geometry (fixed units in command names)");
  fDetMsg->DeclareProperty("crystalXYmm", crystalXYmm);
  fDetMsg->DeclareProperty("crystalThickMm", crystalThickMm);
  fDetMsg->DeclareProperty("electrodeXYmm", electrodeXYmm);
  fDetMsg->DeclareProperty("electrodeAuNm", electrodeAuNm);
  fDetMsg->DeclareProperty("electrodeCrNm", electrodeCrNm);
  fDetMsg->DeclareProperty("deadFrontUm", deadFrontUm);
  fDetMsg->DeclareProperty("deadBackUm", deadBackUm);
  fDetMsg->DeclareProperty("deadLateralUm", deadLateralUm);
  fDetMsg->DeclareProperty("carrierMat", carrierMat);
  fDetMsg->DeclareProperty("carrierThickMm", carrierThickMm);
  fDetMsg->DeclareProperty("frontWallMm", frontWallMm);
  fDetMsg->DeclareProperty("sideWallMm", sideWallMm);
  fDetMsg->DeclareProperty("backWallMm", backWallMm);
  fDetMsg->DeclareProperty("innerGapMm", innerGapMm);
  fDetMsg->DeclareProperty("windowMat", windowMat);
  fDetMsg->DeclareProperty("windowThickUm", windowThickUm);
  fDetMsg->DeclareProperty("worldMat", worldMat);
  fDetMsg->DeclareProperty("stepLimitUm", stepLimitUm);

  fGunMsg = std::make_unique<G4GenericMessenger>(this, "/b7/gun/", "Primary source");
  fGunMsg->DeclareProperty("mode", mode);
  fGunMsg->DeclareProperty("particle", particle);
  fGunMsg->DeclareProperty("eminMeV", eminMeV);
  fGunMsg->DeclareProperty("emaxMeV", emaxMeV);
  fGunMsg->DeclareProperty("halfSizeMm", halfSizeMm);
  fGunMsg->DeclareProperty("z0Mm", z0Mm);
  fGunMsg->DeclareProperty("direction", direction);

  fGunMsg->DeclareMethod(
      "addComponent", &B7Config::AddFieldComponent,
      "Add a field-mode component: name|particle|rate_hz|cdf_path|geom");
  fGunMsg->DeclareProperty("liveTimeS", liveTimeS);

  fOutMsg = std::make_unique<G4GenericMessenger>(this, "/b7/out/", "Event output");
  fOutMsg->DeclareProperty("dir", outputDir);
  fOutMsg->DeclareProperty("prefix", prefix);
}

B7Config::~B7Config() = default;

G4double B7Config::BeamAreaCm2() {
  const G4double sideCm = 2.0 * halfSizeMm / 10.0;
  return sideCm * sideCm;
}

G4String B7Config::GeometryHash() {
  std::ostringstream s;
  s << std::setprecision(9) << crystalXYmm << '|' << crystalThickMm << '|'
    << electrodeXYmm << '|' << electrodeAuNm << '|' << electrodeCrNm << '|'
    << deadFrontUm << '|' << deadBackUm << '|' << deadLateralUm << '|'
    << carrierMat << '|' << carrierThickMm << '|' << frontWallMm << '|'
    << sideWallMm << '|' << backWallMm << '|' << innerGapMm << '|'
    << windowMat << '|' << windowThickUm << '|' << worldMat;
  const std::string str = s.str();
  std::uint64_t h = 1469598103934665603ULL;  // FNV-1a 64
  for (unsigned char c : str) {
    h ^= c;
    h *= 1099511628211ULL;
  }
  std::ostringstream out;
  out << std::hex << std::setfill('0') << std::setw(16) << h;
  return out.str();
}
