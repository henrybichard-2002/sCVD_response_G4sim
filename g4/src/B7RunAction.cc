#include "B7RunAction.hh"
#include "B7Config.hh"

#include "G4Run.hh"
#include "G4Threading.hh"
#include "Randomize.hh"
#include "globals.hh"

#include <cstdio>
#include <filesystem>
#include <sstream>

namespace fs = std::filesystem;

namespace {

std::string WorkerPath(int tid) {
  std::ostringstream s;
  s << B7Config::outputDir << "/" << B7Config::prefix << "_t" << tid << ".bin";
  return s.str();
}

bool WritesEvents(const B7RunAction* ra) {
  return !ra->IsMaster() || !G4Threading::IsMultithreadedApplication();
}

}  // namespace

void B7RunAction::BeginOfRunAction(const G4Run*) {
  if (!WritesEvents(this)) return;
  fs::create_directories(std::string(B7Config::outputDir));
  const int tid = std::max(G4Threading::G4GetThreadId(), 0);
  fOut.open(WorkerPath(tid), std::ios::binary | std::ios::trunc);
  fBuffer.reserve(4096);
}

void B7RunAction::Append(const B7EventRecord& rec) {
  fBuffer.push_back(rec);
  if (fBuffer.size() >= 4096) Flush();
}

void B7RunAction::Flush() {
  if (!fBuffer.empty()) {
    fOut.write(reinterpret_cast<const char*>(fBuffer.data()),
               static_cast<std::streamsize>(fBuffer.size() * sizeof(B7EventRecord)));
    fBuffer.clear();
  }
}

void B7RunAction::EndOfRunAction(const G4Run* run) {
  if (WritesEvents(this)) {
    Flush();
    fOut.close();
  }
  if (!IsMaster()) return;

  // Merge worker files into prefix.bin.
  const std::string merged =
      std::string(B7Config::outputDir) + "/" + std::string(B7Config::prefix) + ".bin";
  std::ofstream out(merged, std::ios::binary | std::ios::trunc);
  std::uintmax_t bytes = 0;
  for (int tid = 0; tid < 1024; ++tid) {
    const std::string wp = WorkerPath(tid);
    if (!fs::exists(wp)) continue;
    const auto size = fs::file_size(wp);
    if (size > 0) {
      // Note: `out << in.rdbuf()` on an empty file would set failbit on
      // `out` and silently drop every later worker file.
      std::ifstream in(wp, std::ios::binary);
      out << in.rdbuf();
      bytes += size;
    }
    fs::remove(wp);
  }
  if (!out.good()) {
    G4Exception("B7RunAction::EndOfRunAction", "b7merge", FatalException,
                "merged event file write failed");
  }
  out.close();

  const char* hp = std::getenv("G4PARTICLEHPDATA");
  if (!hp) hp = std::getenv("G4NEUTRONHPDATA");
  std::ostringstream j;
  j << "{\n"
    << "  \"format\": \"b7events-v1\",\n"
    << "  \"record_bytes\": " << sizeof(B7EventRecord) << ",\n"
    << "  \"fields\": [\"edep_kev:f4\", \"einc_kev:f4\", \"depth_um:f4\", "
       "\"time_ns:f4\", \"channel:i2\", \"flags:i2\"],\n"
    << "  \"mode\": \"" << B7Config::mode << "\",\n"
    << "  \"particle\": \"" << B7Config::particle << "\",\n"
    << "  \"emin_mev\": " << B7Config::eminMeV << ",\n"
    << "  \"emax_mev\": " << B7Config::emaxMeV << ",\n"
    << "  \"live_time_s\": " << B7Config::liveTimeS << ",\n"
    << "  \"field_components\": [";
  for (std::size_t i = 0; i < B7Config::fieldComponents.size(); ++i) {
    j << (i ? ", " : "") << '"' << B7Config::fieldComponents[i] << '"';
  }
  j << "],\n"
    << "  \"histories\": " << run->GetNumberOfEvent() << ",\n"
    << "  \"n_events\": " << bytes / sizeof(B7EventRecord) << ",\n"
    << "  \"beam_area_cm2\": " << B7Config::BeamAreaCm2() << ",\n"
    << "  \"geometry_hash\": \"" << B7Config::GeometryHash() << "\",\n"
    << "  \"physics_list\": \"QGSP_BIC_HP_EMZ+G4IonElasticPhysics+StepLimiter\",\n"
    << "  \"hp_library\": \"" << (hp ? hp : "") << "\",\n"
    << "  \"seed\": " << G4Random::getTheSeed() << ",\n"
    << "  \"version\": \"0.1.0\"\n"
    << "}\n";
  std::ofstream sidecar(std::string(B7Config::outputDir) + "/" +
                        std::string(B7Config::prefix) + ".json");
  sidecar << j.str();
}
