// Stopping powers of alpha particles, with Geant4.
//
//   alpha_stopping OUT.csv
//
// Total stopping power (MeV cm2/g) of every element that eprdating.onegroup
// knows, for energies from 0.01 to 10 MeV: the table of eprdating.alpha.

#include "G4Alpha.hh"
#include "G4Box.hh"
#include "G4EmCalculator.hh"
#include "G4EmParameters.hh"
#include "G4EmStandardPhysics_option4.hh"
#include "G4LogicalVolume.hh"
#include "G4NistManager.hh"
#include "G4PVPlacement.hh"
#include "G4ParticleGun.hh"
#include "G4RunManager.hh"
#include "G4RunManagerFactory.hh"
#include "G4SystemOfUnits.hh"
#include "G4VModularPhysicsList.hh"
#include "G4VUserDetectorConstruction.hh"
#include "G4VUserPrimaryGeneratorAction.hh"

#include <cmath>
#include <fstream>
#include <string>
#include <vector>

namespace {
const std::vector<std::string> ELEMENTS{"H", "C", "N", "O", "Na", "Mg", "Al", "Si", "P", "K", "Ca", "Fe"};

G4Material* pure(const std::string& s) { return G4NistManager::Instance()->FindOrBuildMaterial("G4_" + s); }

struct Detector : G4VUserDetectorConstruction {  // a cube of each element
  G4VPhysicalVolume* Construct() override {
    auto world = new G4LogicalVolume(new G4Box("w", 10 * m, 10 * m, 10 * m), pure("AIR"), "w");
    auto pw = new G4PVPlacement(nullptr, {}, world, "w", nullptr, false, 0);
    int i = 0;
    for (auto& s : ELEMENTS)
      new G4PVPlacement(nullptr, G4ThreeVector(0, 0, 10 * cm * i++),
                        new G4LogicalVolume(new G4Box(s, 1 * cm, 1 * cm, 1 * cm), pure(s), s), s, world, false, 0);
    return pw;
  }
};

struct Physics : G4VModularPhysicsList {
  Physics() { RegisterPhysics(new G4EmStandardPhysics_option4(0)); }
};

struct Gun : G4VUserPrimaryGeneratorAction {
  G4ParticleGun gun{1};
  void GeneratePrimaries(G4Event* ev) override {
    gun.SetParticleDefinition(G4Alpha::Definition());
    gun.SetParticleEnergy(1 * MeV);
    gun.GeneratePrimaryVertex(ev);
  }
};
}  // namespace

int main(int argc, char** argv) {
  if (argc < 2) return 1;
  auto rm = G4RunManagerFactory::CreateRunManager(G4RunManagerType::SerialOnly);
  rm->SetUserInitialization(new Detector);
  rm->SetUserInitialization(new Physics);
  rm->SetUserAction(new Gun);
  G4EmParameters::Instance()->SetVerbose(0);
  rm->SetVerboseLevel(0);
  rm->Initialize();
  rm->BeamOn(1);  // builds the tables
  std::ofstream f(argv[1]);
  f << "energy_MeV";
  for (auto& s : ELEMENTS) f << ',' << s;
  f << '\n';
  auto calc = new G4EmCalculator;
  for (int k = 0; k <= 60; ++k) {
    double E = 0.01 * std::pow(10, 0.05 * k);
    f << E;
    for (auto& s : ELEMENTS)
      f << ',' << calc->ComputeTotalDEDX(E * MeV, G4Alpha::Definition(), pure(s), 10 * GeV) / pure(s)->GetDensity() /
                      (MeV * cm2 / g);
    f << '\n';
  }
  delete calc;
  delete rm;
  return 0;
}
