// b7sim: B7 diamond detector response simulation. Batch only:
//   b7sim <macro>
// Threads are set in the macro with /run/numberOfThreads before /run/initialize.
#include "B7ActionInitialization.hh"
#include "B7Config.hh"
#include "B7DetectorConstruction.hh"

#include "G4IonElasticPhysics.hh"
#include "G4ParticleHPManager.hh"
#include "G4PhysListFactory.hh"
#include "G4RunManagerFactory.hh"
#include "G4StepLimiterPhysics.hh"
#include "G4UImanager.hh"

#include <iostream>

int main(int argc, char** argv) {
  if (argc != 2) {
    std::cerr << "usage: b7sim <macro>\n";
    return 2;
  }

  auto* runManager =
      G4RunManagerFactory::CreateRunManager(G4RunManagerType::Default);

  auto config = std::make_unique<B7Config>();

  runManager->SetUserInitialization(new B7DetectorConstruction);

  G4PhysListFactory factory;
  auto* physics = factory.GetReferencePhysList("QGSP_BIC_HP_EMZ");
  physics->RegisterPhysics(new G4IonElasticPhysics);
  physics->RegisterPhysics(new G4StepLimiterPhysics);
  runManager->SetUserInitialization(physics);

  runManager->SetUserInitialization(new B7ActionInitialization);

  // Instantiate the particle-HP manager now so its UI commands
  // (/process/had/particle_hp/..., e.g. use_NRESP71_model) exist when the
  // macro runs; otherwise they are only registered at /run/initialize.
  G4ParticleHPManager::GetInstance();

  auto* ui = G4UImanager::GetUIpointer();
  const G4int rc = ui->ApplyCommand(G4String("/control/execute ") + argv[1]);
  delete runManager;
  return rc == 0 ? 0 : 1;
}
