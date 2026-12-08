#include "B7FieldSource.hh"
#include "B7Config.hh"

#include "Randomize.hh"
#include "globals.hh"

#include <fstream>
#include <sstream>

thread_local int B7FieldSource::lastComponent = -1;

namespace {

std::vector<std::string> Split(const std::string& s, char sep) {
  std::vector<std::string> out;
  std::stringstream ss(s);
  std::string item;
  while (std::getline(ss, item, sep)) out.push_back(item);
  return out;
}

}  // namespace

G4double B7FieldComponent::SampleEnergyMeV() const {
  const G4double u = G4UniformRand();
  const auto it = std::lower_bound(cdf.begin(), cdf.end(), u);
  const std::size_t i = std::min<std::size_t>(it - cdf.begin(), cdf.size() - 1);
  if (i == 0) return e_mev[0];
  const G4double c0 = cdf[i - 1], c1 = cdf[i];
  const G4double f = (c1 > c0) ? (u - c0) / (c1 - c0) : 0.5;
  return e_mev[i - 1] + f * (e_mev[i] - e_mev[i - 1]);
}

const B7FieldSource& B7FieldSource::Instance() {
  static thread_local B7FieldSource instance;
  return instance;
}

B7FieldSource::B7FieldSource() {
  G4double total = 0;
  for (const auto& spec : B7Config::fieldComponents) {
    const auto parts = Split(spec, '|');
    if (parts.size() != 5) {
      G4Exception("B7FieldSource", "b7field", FatalException,
                  ("bad component spec: " + spec).c_str());
    }
    B7FieldComponent c;
    c.name = parts[0];
    c.particle = parts[1];
    c.rate_hz = std::stod(parts[2]);
    std::ifstream table(parts[3]);
    if (!table) {
      G4Exception("B7FieldSource", "b7field", FatalException,
                  ("cannot open CDF table: " + parts[3]).c_str());
    }
    G4double e, f;
    while (table >> e >> f) {
      c.e_mev.push_back(e);
      c.cdf.push_back(f);
    }
    if (c.cdf.size() < 2) {
      G4Exception("B7FieldSource", "b7field", FatalException,
                  ("CDF table too short: " + parts[3]).c_str());
    }
    if (parts[4].rfind("iso_box:", 0) == 0) {
      const auto v = Split(parts[4].substr(8), ',');
      if (v.size() != 6) {
        G4Exception("B7FieldSource", "b7field", FatalException,
                    ("bad iso_box spec: " + parts[4]).c_str());
      }
      c.parallel = false;
      c.boxCenterMm = {std::stod(v[0]), std::stod(v[1]), std::stod(v[2])};
      c.boxHalfMm = {std::stod(v[3]), std::stod(v[4]), std::stod(v[5])};
    }
    total += c.rate_hz;
    fComps.push_back(std::move(c));
    fRateCdf.push_back(total);
  }
  if (fComps.empty()) {
    G4Exception("B7FieldSource", "b7field", FatalException,
                "field mode with no components");
  }
  for (auto& r : fRateCdf) r /= total;
}

const B7FieldComponent& B7FieldSource::Pick() const {
  const G4double u = G4UniformRand();
  const auto it = std::lower_bound(fRateCdf.begin(), fRateCdf.end(), u);
  const std::size_t i = std::min<std::size_t>(it - fRateCdf.begin(), fComps.size() - 1);
  lastComponent = static_cast<int>(i);
  return fComps[i];
}
