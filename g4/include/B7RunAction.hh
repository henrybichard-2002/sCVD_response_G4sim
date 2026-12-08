#ifndef B7RunAction_hh
#define B7RunAction_hh

#include "B7EventRecord.hh"
#include "G4UserRunAction.hh"

#include <fstream>
#include <vector>

// Workers write prefix_t<id>.bin in the output dir; the master merges them
// into prefix.bin and writes the prefix.json sidecar at end of run.
class B7RunAction : public G4UserRunAction {
 public:
  void BeginOfRunAction(const G4Run*) override;
  void EndOfRunAction(const G4Run*) override;

  void Append(const B7EventRecord& rec);

 private:
  void Flush();
  std::ofstream fOut;
  std::vector<B7EventRecord> fBuffer;
};

#endif
