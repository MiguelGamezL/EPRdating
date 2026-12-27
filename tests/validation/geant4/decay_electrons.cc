// Energies of the electrons (beta, conversion, Auger) emitted by one nuclide,
// with the decay data of Geant4 (ENSDF).
//
//   decay_electrons OUT.csv Z A EXCITATION_keV N SEED
//
// The daughter is not followed. Output: mean energy of the electrons in each bin
// of 5 keV, and electrons per decay.

#include "G4Box.hh"
#include "G4DecayPhysics.hh"
#include "G4Electron.hh"
#include "G4EmStandardPhysics_option4.hh"
#include "G4Event.hh"
#include "G4GenericIon.hh"
#include "G4IonTable.hh"
#include "G4Ions.hh"
#include "G4LogicalVolume.hh"
#include "G4LossTableManager.hh"
#include "G4Material.hh"
#include "G4DeexPrecoParameters.hh"
#include "G4NuclearLevelData.hh"
#include "G4NucleusLimits.hh"
#include "G4PVPlacement.hh"
#include "G4ParticleGun.hh"
#include "G4RadioactiveDecay.hh"
#include "G4RadioactiveDecayPhysics.hh"
#include "G4RunManagerFactory.hh"
#include "G4StackManager.hh"
#include "G4SystemOfUnits.hh"
#include "G4Track.hh"
#include "G4UImanager.hh"
#include "G4UserStackingAction.hh"
#include "G4VModularPhysicsList.hh"
#include "G4VUserDetectorConstruction.hh"
#include "G4VUserPrimaryGeneratorAction.hh"
#include "Randomize.hh"

#include <fstream>
#include <string>
#include <vector>

namespace {
std::vector<double> hist(700, 0.0);
std::vector<double> sum(hist.size());  // energy in each bin, MeV  // 5 keV bins to 3.5 MeV
int Z, A; double X;

struct Box : G4VUserDetectorConstruction {
  G4VPhysicalVolume* Construct() override {
    auto m = new G4Material("gas", 1, 1.008 * g / mole, 1e-20 * g / cm3);
    auto l = new G4LogicalVolume(new G4Box("w", 1 * m_(), 1 * m_(), 1 * m_()), m, "w");
    return new G4PVPlacement(nullptr, {}, l, "w", nullptr, false, 0);
  }
  static double m_() { return 1000 * mm; }
};
struct Phys : G4VModularPhysicsList {
  Phys() { RegisterPhysics(new G4EmStandardPhysics_option4(0)); RegisterPhysics(new G4DecayPhysics(0));
           RegisterPhysics(new G4RadioactiveDecayPhysics(0)); }
};
struct Gun : G4VUserPrimaryGeneratorAction {
  G4ParticleGun gun{1};
  void GeneratePrimaries(G4Event* e) override {
    gun.SetParticleDefinition(G4IonTable::GetIonTable()->GetIon(Z, A, X * keV));
    gun.SetParticleCharge(0); gun.SetParticleEnergy(0); gun.SetParticlePosition({});
    gun.GeneratePrimaryVertex(e);
  }
};
struct Stack : G4UserStackingAction {
  G4ClassificationOfNewTrack ClassifyNewTrack(const G4Track* t) override {
    if (t->GetTrackID() == 1) return fUrgent;
    if (t->GetDefinition() == G4Electron::Definition()) {
      int i = (int)(t->GetKineticEnergy() / (5 * keV));
      if (i >= 0 && i < (int)hist.size()) { hist[i] += 1; sum[i] += t->GetKineticEnergy() / MeV; }
      return fKill;
    }
    // an excited daughter is followed while it de-excites at once (conversion
    // and Auger electrons); a long-lived isomer is an emitter of its own
    auto ion = dynamic_cast<const G4Ions*>(t->GetDefinition());
    if (ion && ion->GetExcitationEnergy() > 1 * eV && ion->GetPDGLifeTime() >= 0 && ion->GetPDGLifeTime() < 1 * s)
      return fUrgent;
    return fKill;
  }
};
}  // namespace

int main(int argc, char** argv) {
  if (argc < 7) return 1;
  Z = atoi(argv[2]); A = atoi(argv[3]); X = atof(argv[4]);
  long n = atol(argv[5]);
  G4Random::setTheSeed(atol(argv[6]));
  auto rm = G4RunManagerFactory::CreateRunManager(G4RunManagerType::SerialOnly);
  rm->SetUserInitialization(new Box); rm->SetUserInitialization(new Phys);
  rm->SetUserAction(new Gun); rm->SetUserAction(new Stack);
  rm->SetVerboseLevel(0);
  auto ui = G4UImanager::GetUIpointer();
  ui->ApplyCommand("/process/had/deex/correlatedGamma false");
  ui->ApplyCommand("/process/em/auger true"); ui->ApplyCommand("/process/em/deexcitationIgnoreCut true");
  rm->Initialize();
  ui->ApplyCommand("/process/had/rdm/thresholdForVeryLongDecayTime 1.0e+60 year");
  ui->ApplyCommand("/process/had/rdm/verbose 0");
  rm->BeamOn((G4int)n);
  std::ofstream f(argv[1]);
  f << "energy_MeV,electrons_per_decay\n";
  for (size_t i = 0; i < hist.size(); ++i)
    if (hist[i] > 0) f << sum[i] / hist[i] << ',' << hist[i] / n << '\n';
  delete rm;
  return 0;
}
