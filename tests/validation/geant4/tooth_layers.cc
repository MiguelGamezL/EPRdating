// Electron dose in the enamel of a planar tooth, with Geant4.
//
//   tooth_layers OUT.csv ENAMEL_UM DENTINE_UM SEDIMENT_WATER N SEED SOURCE E1 E2 ...
//
// Layers along z, very wide in x and y: sediment | enamel | dentine | sediment,
// the geometry of eprdating.ToothLayers with its default materials and
// densities. Electrons of one energy are born uniformly and isotropically in
// the source ("enamel", "dentine", "sediment": both sides), no farther from
// the enamel than they can travel. Written for every 10 um of enamel: the dose
// per unit of the dose the source gives in an infinite medium of its own.

#include "G4Box.hh"
#include "G4Electron.hh"
#include "G4Element.hh"
#include "G4EmStandardPhysics_option4.hh"
#include "G4EmParameters.hh"
#include "G4Event.hh"
#include "G4LogicalVolume.hh"
#include "G4Material.hh"
#include "G4PVPlacement.hh"
#include "G4ParticleGun.hh"
#include "G4PhysicalConstants.hh"
#include "G4ProductionCuts.hh"
#include "G4RunManager.hh"
#include "G4RunManagerFactory.hh"
#include "G4Step.hh"
#include "G4SystemOfUnits.hh"
#include "G4UserEventAction.hh"
#include "G4UserSteppingAction.hh"
#include "G4VModularPhysicsList.hh"
#include "G4VUserDetectorConstruction.hh"
#include "G4VUserPrimaryGeneratorAction.hh"
#include "Randomize.hh"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <string>
#include <vector>

namespace {
double enamelT, dentineT, water;            // mm, mm, g water per g dry
const double sedimentT = 12.0;              // mm, more than any electron here travels
const double BIN = 0.010;                   // mm
std::string source;
std::vector<double> dep, dep2;              // energy per bin: sum and sum of squares per event
std::vector<double> now;
double rhoSed;                              // g/cm3

G4Element* el(const char* s, double z, double a) { return new G4Element(s, s, z, a * g / mole); }

struct Detector : G4VUserDetectorConstruction {
  G4VPhysicalVolume* Construct() override {
    auto H = el("H", 1, 1.008), C = el("C", 6, 12.011), N = el("N", 7, 14.007), O = el("O", 8, 15.999),
         P = el("P", 15, 30.974), Ca = el("Ca", 20, 40.078), Si = el("Si", 14, 28.085);
    (void)N;
    auto apatite = new G4Material("apatite", 3.0 * g / cm3, 4);  // Ca10(PO4)6(OH)2
    double m = 10 * 40.078 + 6 * 30.974 + 26 * 15.999 + 2 * 1.008;
    apatite->AddElement(Ca, 10 * 40.078 / m); apatite->AddElement(P, 6 * 30.974 / m);
    apatite->AddElement(O, 26 * 15.999 / m); apatite->AddElement(H, 2 * 1.008 / m);
    // dentine: the composition is written by the Python driver (dentine.txt)
    std::ifstream f("dentine.txt");
    std::vector<std::pair<std::string, double>> comp; std::string s; double w;
    while (f >> s >> w) comp.push_back({s, w});
    auto dentine = new G4Material("dentine", 2.82 * g / cm3, (int)comp.size());
    for (auto& c : comp) {
      G4Element* e = c.first == "H" ? H : c.first == "C" ? C : c.first == "N" ? N : c.first == "O" ? O
                     : c.first == "P" ? P : Ca;
      dentine->AddElement(e, c.second);
    }
    auto silica = new G4Material("silica", 2.0 * g / cm3, 2);
    silica->AddElement(Si, 28.085 / (28.085 + 2 * 15.999)); silica->AddElement(O, 2 * 15.999 / (28.085 + 2 * 15.999));
    auto h2o = new G4Material("water", 1.0 * g / cm3, 2);
    h2o->AddElement(H, 2 * 1.008 / 18.015); h2o->AddElement(O, 15.999 / 18.015);
    rhoSed = 2.0;  // the mass thickness is what matters in an infinite layer
    auto sed = new G4Material("sediment", rhoSed * g / cm3, water > 0 ? 2 : 1);
    sed->AddMaterial(silica, 1.0 / (1.0 + water));
    if (water > 0) sed->AddMaterial(h2o, water / (1.0 + water));

    const double W = 2000 * mm;
    double zTot = 2 * sedimentT + enamelT + dentineT;
    auto world = new G4LogicalVolume(new G4Box("w", W, W, zTot / 2 * mm), sed, "world");
    auto pw = new G4PVPlacement(nullptr, {}, world, "world", nullptr, false, 0);
    auto put = [&](const char* n, G4Material* mat, double z0, double t) {
      auto l = new G4LogicalVolume(new G4Box(n, W, W, t / 2 * mm), mat, n);
      new G4PVPlacement(nullptr, G4ThreeVector(0, 0, (z0 + t / 2 - zTot / 2) * mm), l, n, world, false, 0);
    };
    put("enamel", apatite, sedimentT, enamelT);
    if (dentineT > 0) put("dentine", dentine, sedimentT + enamelT, dentineT);
    return pw;
  }
};

struct Physics : G4VModularPhysicsList {
  Physics() {
    RegisterPhysics(new G4EmStandardPhysics_option4(0));
    defaultCutValue = 0.002 * mm;
  }
  void SetCuts() override {
    SetCutsWithDefault();
    G4ProductionCutsTable::GetProductionCutsTable()->SetEnergyRange(990 * eV, 1 * GeV);
  }
};

double energy = 1.0;  // MeV
double reach = 0.0;   // mm of source, measured from the enamel
double weightMass = 0.0;

// CSDA range is below 0.6 E - 0.09 (Katz-Penfold) + margin, in g/cm2
double range(double E) {
  double r = E > 2.5 ? 0.530 * E - 0.106 : 0.412 * std::pow(E, 1.265 - 0.0954 * std::log(E));
  return 1.25 * r + 0.0015;
}

struct Gun : G4VUserPrimaryGeneratorAction {
  G4ParticleGun gun{1};
  Gun() { gun.SetParticleDefinition(G4Electron::Definition()); }
  void GeneratePrimaries(G4Event* ev) override {
    double zTot = 2 * sedimentT + enamelT + dentineT, z = 0;
    double u = G4UniformRand();
    if (source == "enamel") z = sedimentT + u * enamelT;
    else if (source == "dentine") z = sedimentT + enamelT + u * reach;
    else {  // both sides; the inner one shielded by the dentine
      double inner = std::max(0.0, reach - dentineT * 2.82 / rhoSed);
      double x = u * (reach + inner);
      z = x < reach ? sedimentT - x : sedimentT + enamelT + dentineT + (x - reach);
    }
    double c = 2 * G4UniformRand() - 1, p = twopi * G4UniformRand(), s = std::sqrt(1 - c * c);
    gun.SetParticleEnergy(energy * MeV);
    gun.SetParticlePosition(G4ThreeVector(0, 0, (z - zTot / 2) * mm));
    gun.SetParticleMomentumDirection(G4ThreeVector(s * std::cos(p), s * std::sin(p), c));
    gun.GeneratePrimaryVertex(ev);
    std::fill(now.begin(), now.end(), 0.0);
  }
};

struct Score : G4UserSteppingAction {
  void UserSteppingAction(const G4Step* st) override {
    double e = st->GetTotalEnergyDeposit();
    if (e <= 0) return;
    if (st->GetPreStepPoint()->GetPhysicalVolume()->GetName() != "enamel") return;
    double zTot = 2 * sedimentT + enamelT + dentineT;
    double a = st->GetPreStepPoint()->GetPosition().z() / mm, b = st->GetPostStepPoint()->GetPosition().z() / mm;
    double z = a + G4UniformRand() * (b - a) + zTot / 2 - sedimentT;
    int i = std::min<int>((int)now.size() - 1, std::max(0, (int)(z / BIN)));
    now[i] += e / MeV;
  }
};

struct Tally : G4UserEventAction {
  void EndOfEventAction(const G4Event*) override {
    for (size_t i = 0; i < now.size(); ++i) { dep[i] += now[i]; dep2[i] += now[i] * now[i]; }
  }
};
}  // namespace

int main(int argc, char** argv) {
  if (argc < 9) return 1;
  std::string out = argv[1];
  enamelT = atof(argv[2]) * 1e-3; dentineT = atof(argv[3]) * 1e-3; water = atof(argv[4]);
  long n = atol(argv[5]);
  G4Random::setTheSeed(atol(argv[6]));
  source = argv[7];
  auto rm = G4RunManagerFactory::CreateRunManager(G4RunManagerType::SerialOnly);
  rm->SetUserInitialization(new Detector);
  rm->SetUserInitialization(new Physics);
  rm->SetUserAction(new Gun); rm->SetUserAction(new Score); rm->SetUserAction(new Tally);
  G4EmParameters::Instance()->SetVerbose(0);
  rm->SetVerboseLevel(0);
  now.assign((size_t)std::lround(enamelT / BIN), 0.0);
  rm->Initialize();
  std::ofstream f(out);
  f << "energy_MeV,z_um,fraction,sigma\n";
  for (int k = 8; k < argc; ++k) {
    energy = atof(argv[k]);
    double R = range(energy);  // g/cm2
    double mass;               // g/cm2 of source where the electrons are born
    if (source == "enamel") mass = enamelT * 0.1 * 3.0;
    else if (source == "dentine") { reach = std::min(dentineT, R / 2.82 * 10); mass = reach * 0.1 * 2.82; }
    else {
      reach = std::min(sedimentT, R / rhoSed * 10);
      mass = (reach + std::max(0.0, reach - dentineT * 2.82 / rhoSed)) * 0.1 * rhoSed;
    }
    dep.assign(now.size(), 0.0); dep2.assign(now.size(), 0.0);
    rm->BeamOn((G4int)n);
    double binMass = BIN * 0.1 * 3.0;  // g/cm2
    // dose in the bin / (energy emitted per gram of source)
    for (size_t i = 0; i < dep.size(); ++i) {
      double mean = dep[i] / n, var = (dep2[i] / n - mean * mean) / n;
      f << energy << ',' << (i + 0.5) * BIN * 1e3 << ',' << mean / binMass / (energy / mass) << ','
        << std::sqrt(std::max(var, 0.0)) / binMass / (energy / mass) << '\n';
    }
    f.flush();
  }
  delete rm;
  return 0;
}
