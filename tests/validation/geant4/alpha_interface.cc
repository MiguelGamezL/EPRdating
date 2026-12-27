// Alpha dose in enamel beside another medium, with Geant4.
//
//   alpha_interface OUT.csv MATERIAL SOURCE N SEED E1 E2 ...
//
// Two half-spaces, as in interface.cc: enamel (hydroxyapatite) and MATERIAL
// ("apatite", "dentine" or "silica"). Alphas of one energy are born uniformly
// and in all directions in one of them (SOURCE: "outside" or "enamel"), no
// farther from the boundary than they can travel. For every energy two lines
// ("energy" and "track"): the energy, the mean range in enamel and in the
// source (um), and, for every 0.5 um of enamel from the boundary, the energy
// left there or the length of the tracks, over what an infinite source gives.

#include "G4Box.hh"
#include "G4Alpha.hh"
#include "G4Element.hh"
#include "G4EmCalculator.hh"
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
const int NBIN = 160;
const double BIN = 0.5e-4;  // cm
std::string material;
bool inEnamel = false;  // where the alphas are born
double rho = 1.0, energy = 1.0, reach = 1.0;  // g/cm3, MeV, cm of the source that matters
std::vector<double> dep(NBIN), track(NBIN);
G4UserLimits fine(0.25 * um);
G4Material *enamelMaterial, *sourceMaterial;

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
    w->SetUserLimits(&fine); e->SetUserLimits(&fine);
    enamelMaterial = apatite; sourceMaterial = inEnamel ? apatite : m;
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
  Gun() { gun.SetParticleDefinition(G4Alpha::Definition()); }
  void GeneratePrimaries(G4Event* ev) override {
    double c = 2 * G4UniformRand() - 1, p = twopi * G4UniformRand(), s = std::sqrt(1 - c * c);
    gun.SetParticleEnergy(energy * MeV);
    double u = G4UniformRand() * reach;
    gun.SetParticlePosition(G4ThreeVector(0, 0, (inEnamel ? u : -u) * cm));
    gun.SetParticleMomentumDirection(G4ThreeVector(s * std::cos(p), s * std::sin(p), c));
    gun.GeneratePrimaryVertex(ev);
  }
};

struct Score : G4UserSteppingAction {
  void UserSteppingAction(const G4Step* st) override {
    double a = st->GetPreStepPoint()->GetPosition().z() / cm, b = st->GetPostStepPoint()->GetPosition().z() / cm;
    double x = (a + G4UniformRand() * (b - a)) / BIN;
    if (x < 0 || x >= NBIN) return;
    dep[(int)x] += st->GetTotalEnergyDeposit() / MeV;
    if (st->GetTrack()->GetParticleDefinition() == G4Alpha::Definition()) track[(int)x] += st->GetStepLength() / cm;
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
  auto par = G4EmParameters::Instance();
  par->SetVerbose(0);
  par->SetBuildCSDARange(true);
  rm->SetVerboseLevel(0);
  rm->Initialize();
  rm->BeamOn(1);  // builds the tables that the calculator reads
  // Electrons travel far less than a bin: their energy stays where the alpha left it.
  auto calc = new G4EmCalculator;  // gone before the run manager
  for (int k = 6; k < argc; ++k) {
    energy = atof(argv[k]);
    double inE = calc->GetCSDARange(energy * MeV, G4Alpha::Definition(), enamelMaterial) / cm;
    double inS = calc->GetCSDARange(energy * MeV, G4Alpha::Definition(), sourceMaterial) / cm;
    reach = inEnamel ? NBIN * BIN + 1.1 * inE : 1.1 * inS;
    std::fill(dep.begin(), dep.end(), 0.0); std::fill(track.begin(), track.end(), 0.0);
    rm->BeamOn((G4int)n);
    // per unit of volume: what is emitted in a bin of the source, over the ratio of densities (dose, not energy)
    double emitted = n * BIN / reach, mass = inEnamel ? 1.0 : rho / 3.0;
    for (int what = 0; what < 2; ++what) {
      f << (what ? "track" : "energy") << ',' << energy << ',' << inE * 1e4 << ',' << inS * 1e4;
      for (int i = 0; i < NBIN; ++i)
        f << ',' << (what ? track[i] / (emitted * inE) : dep[i] / (emitted * energy)) * mass;
      f << '\n';
    }
    f.flush();
  }
  delete calc;
  delete rm;
  return 0;
}
