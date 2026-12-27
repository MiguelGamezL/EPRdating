// Electron dose in enamel beside another medium, with Geant4.
//
//   interface OUT.csv MATERIAL SOURCE N SEED E1 E2 ...
//
// Two half-spaces: enamel (hydroxyapatite) and MATERIAL ("apatite", "dentine"
// or "silica", the compositions of eprdating.ToothLayers; that of the dentine
// is read from dentine.txt). Electrons of one energy are born uniformly and in
// all directions in one of them (SOURCE: "outside" or "enamel"), no farther
// from the boundary than they can travel. For every energy one line: the
// energy, the reach X(E) in g/cm2, and the integral of the dose from the
// boundary to k/NBIN of the reach (k = 0...), in the enamel, over the dose deep
// inside the source and over X. With SOURCE "enamel" it is the integral of
// what is missing to 1.

#include "G4Box.hh"
#include "G4Electron.hh"
#include "G4Element.hh"
#include "G4EmParameters.hh"
#include "G4EmStandardPhysics_option4.hh"
#include "G4Event.hh"
#include "G4LogicalVolume.hh"
#include "G4Material.hh"
#include "G4PVPlacement.hh"
#include "G4ParticleGun.hh"
#include "G4PhysicalConstants.hh"
#include "G4ProductionCutsTable.hh"
#include "G4RunManager.hh"
#include "G4RunManagerFactory.hh"
#include "G4Step.hh"
#include "G4StepLimiterPhysics.hh"
#include "G4SystemOfUnits.hh"
#include "G4UserLimits.hh"
#include "G4UserSteppingAction.hh"
#include "G4VModularPhysicsList.hh"
#include "G4VUserDetectorConstruction.hh"
#include "G4VUserPrimaryGeneratorAction.hh"
#include "Randomize.hh"

#include <cmath>
#include <cstdlib>
#include <fstream>
#include <string>
#include <vector>

namespace {
const int NBIN = 250;
std::string material;
bool inEnamel = false;  // where the electrons are born
double rho = 1.0, energy = 1.0, reach = 1.0;  // g/cm3, MeV, g/cm2
std::vector<double> dep(NBIN);

// Katz-Penfold range and a little more: farther than any electron gets in depth
double range(double E) {
  return 1.1 * (E > 2.5 ? 0.530 * E - 0.106 : 0.412 * std::pow(E, 1.265 - 0.0954 * std::log(E))) + 1e-5;
}

// Electrons that cannot reach a boundary are otherwise followed in one step, which spoils the
// profile inside a layer: no step is longer than STEP of the reach.
double STEP = 0.02;
G4UserLimits outsideStep, enamelStep;

// depth of source that matters, in reaches: what is missing at a depth x needs the source up to x + 1
double span() { return (inEnamel ? 2.0 : 1.0) * reach; }

struct Detector : G4VUserDetectorConstruction {
  G4VPhysicalVolume* Construct() override {
    auto el = [](const char* s, double z, double a) { return new G4Element(s, s, z, a * g / mole); };
    G4Element *H = el("H", 1, 1.008), *C = el("C", 6, 12.011), *N = el("N", 7, 14.007), *O = el("O", 8, 15.999),
              *P = el("P", 15, 30.974), *Ca = el("Ca", 20, 40.078), *Si = el("Si", 14, 28.085);
    auto apatite = new G4Material("apatite", 3.0 * g / cm3, 4);
    double t = 10 * 40.078 + 6 * 30.974 + 26 * 15.999 + 2 * 1.008;
    apatite->AddElement(Ca, 10 * 40.078 / t); apatite->AddElement(P, 6 * 30.974 / t);
    apatite->AddElement(O, 26 * 15.999 / t); apatite->AddElement(H, 2 * 1.008 / t);
    G4Material* m;
    if (material == "silica") {
      rho = 2.0;
      m = new G4Material("silica", rho * g / cm3, 2);
      m->AddElement(Si, 28.085 / 60.083); m->AddElement(O, 31.998 / 60.083);
    } else if (material == "dentine") {
      rho = 2.82;
      std::ifstream f("dentine.txt");
      std::vector<std::pair<std::string, double>> comp; std::string s; double w;
      while (f >> s >> w) comp.push_back({s, w});
      m = new G4Material("dentine", rho * g / cm3, (int)comp.size());
      for (auto& c : comp)
        m->AddElement(c.first == "H" ? H : c.first == "C" ? C : c.first == "N" ? N : c.first == "O" ? O
                      : c.first == "P" ? P : Ca, c.second);
    } else {
      rho = 3.0;
      m = apatite;
    }
    // the enamel is z > 0
    const double L = 100 * cm;
    auto w = new G4LogicalVolume(new G4Box("w", L, L, L), m, "w");
    auto e = new G4LogicalVolume(new G4Box("e", L, L, L / 2), apatite, "e");
    w->SetUserLimits(&outsideStep); e->SetUserLimits(&enamelStep);
    new G4PVPlacement(nullptr, G4ThreeVector(0, 0, L / 2), e, "e", w, false, 0);
    return new G4PVPlacement(nullptr, {}, w, "w", nullptr, false, 0);
  }
};

struct Physics : G4VModularPhysicsList {
  Physics() {
    RegisterPhysics(new G4EmStandardPhysics_option4(0));
    RegisterPhysics(new G4StepLimiterPhysics);
    defaultCutValue = 0.001 * mm;
  }
  void SetCuts() override {
    SetCutsWithDefault();
    G4ProductionCutsTable::GetProductionCutsTable()->SetEnergyRange(990 * eV, 1 * GeV);
  }
};

struct Gun : G4VUserPrimaryGeneratorAction {
  G4ParticleGun gun{1};
  Gun() { gun.SetParticleDefinition(G4Electron::Definition()); }
  void GeneratePrimaries(G4Event* ev) override {
    double c = 2 * G4UniformRand() - 1, p = twopi * G4UniformRand(), s = std::sqrt(1 - c * c);
    gun.SetParticleEnergy(energy * MeV);
    double u = G4UniformRand() * span();
    gun.SetParticlePosition(G4ThreeVector(0, 0, (inEnamel ? u / 3.0 : -u / rho) * cm));
    gun.SetParticleMomentumDirection(G4ThreeVector(s * std::cos(p), s * std::sin(p), c));
    gun.GeneratePrimaryVertex(ev);
  }
};

struct Score : G4UserSteppingAction {
  void UserSteppingAction(const G4Step* st) override {
    double e = st->GetTotalEnergyDeposit();
    if (e <= 0) return;
    double a = st->GetPreStepPoint()->GetPosition().z() / cm, b = st->GetPostStepPoint()->GetPosition().z() / cm;
    double x = (a + G4UniformRand() * (b - a)) * 3.0 / reach;
    if (x >= 0 && x < 1) dep[(int)(x * NBIN)] += e / MeV;
  }
};
}  // namespace

int main(int argc, char** argv) {
  if (argc < 7) return 1;
  std::ofstream f(argv[1]);
  material = argv[2];
  inEnamel = std::string(argv[3]) == "enamel";
  long n = atol(argv[4]);
  G4Random::setTheSeed(atol(argv[5]));
  auto rm = G4RunManagerFactory::CreateRunManager(G4RunManagerType::SerialOnly);
  rm->SetUserInitialization(new Detector);
  rm->SetUserInitialization(new Physics);
  rm->SetUserAction(new Gun); rm->SetUserAction(new Score);
  if (getenv("STEP")) STEP = atof(getenv("STEP"));
  auto par = G4EmParameters::Instance();
  par->SetVerbose(0);
  rm->SetVerboseLevel(0);
  if (getenv("FINE")) {
    par->SetMscRangeFactor(0.02); par->SetMscStepLimitType(fUseDistanceToBoundary); par->SetMscSkin(3);
    par->SetStepFunction(0.1, atof(getenv("FINE")) * um); par->SetLowestElectronEnergy(100 * eV);
  }
  rm->Initialize();
  for (int k = 6; k < argc; ++k) {
    energy = atof(argv[k]); reach = range(energy);
    std::fill(dep.begin(), dep.end(), 0.0);
    outsideStep.SetMaxAllowedStep(STEP * reach / rho * cm);
    enamelStep.SetMaxAllowedStep(STEP * reach / 3.0 * cm);
    rm->BeamOn((G4int)n);
    f << energy << ',' << reach << ",0";
    double sum = 0;
    for (int i = 0; i < NBIN; ++i) {
      sum += dep[i] / (n * energy) * span() / reach;  // energy in the bin over the energy emitted in one reach
      f << ',' << (inEnamel ? (i + 1.0) / NBIN - sum : sum);
    }
    f << '\n';
    f.flush();
  }
  delete rm;
  return 0;
}
