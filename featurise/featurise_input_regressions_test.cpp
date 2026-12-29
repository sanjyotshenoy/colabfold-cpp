// Offline regression cases for structure, alignment and JSON inputs.
// c++ -std=c++17 -O2 -ffp-contract=off -pthread featurise/featurise_input_regressions_test.cpp -ldl -o /tmp/featurise_input_regressions_test && /tmp/featurise_input_regressions_test
#include "folding_input.h"
#include "esmfold2_export.h"
#include <algorithm>
#include <cassert>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <string>
#include <unistd.h>
#include <vector>

using namespace lf;
namespace fs = std::filesystem;
using Flags = std::vector<std::string>;

static const Entries::E* find(const Entries& entries, const std::string& name) {
  for (const auto& e : entries.list) if (e.name == name) return &e;
  return nullptr;
}
template<class T> static std::vector<T> values(const Entries& entries, const std::string& name) {
  const auto* e = find(entries, name);
  if (!e) throw std::runtime_error("missing " + name);
  std::vector<T> v(e->size());
  if (!v.empty()) std::memcpy(v.data(), e->data(), v.size() * sizeof(T));
  return v;
}
// the token bonds as (from, to) pairs, none when the batch carries no bond matrix
static std::vector<std::pair<int, int>> tokenBonds(const Entries& entries, int tokens) {
  std::vector<std::pair<int, int>> out;
  if (!find(entries, "batch.bondMatrix")) return out;
  const auto m = values<float>(entries, "batch.bondMatrix");
  assert((int)m.size() == tokens * tokens);
  for (int i = 0; i < tokens; ++i) for (int j = 0; j < tokens; ++j) if (m[i * tokens + j] != 0) out.push_back({i, j});
  return out;
}

int main() {
  const fs::path dir = fs::temp_directory_path() / ("featurise_input_regressions_" + std::to_string(getpid()));
  if (!fs::create_directory(dir)) throw std::runtime_error("cannot create test directory");
  struct Cleanup { fs::path dir; ~Cleanup() { std::error_code ec; fs::remove_all(dir, ec); } } cleanup{dir};
  auto write = [&](const std::string& name, const std::string& text) {
    std::ofstream file(dir / name);
    file << text;
    assert(file.good());
    return (dir / name).string();
  };
  const std::string ccd = "--ccd=" + write("ccd.cif",
      "data_CA\n_chem_comp.id CA\n_chem_comp.type NON-POLYMER\nloop_\n_chem_comp_atom.atom_id\n"
      "_chem_comp_atom.type_symbol\n_chem_comp_atom.charge\n_chem_comp_atom.pdbx_model_Cartn_x_ideal\n"
      "_chem_comp_atom.pdbx_model_Cartn_y_ideal\n_chem_comp_atom.pdbx_model_Cartn_z_ideal\nCA CA 2 0 0 0\n#\n"
      "data_EOH\n_chem_comp.id EOH\n_chem_comp.type NON-POLYMER\nloop_\n_chem_comp_atom.atom_id\n"
      "_chem_comp_atom.type_symbol\n_chem_comp_atom.charge\n_chem_comp_atom.pdbx_model_Cartn_x_ideal\n"
      "_chem_comp_atom.pdbx_model_Cartn_y_ideal\n_chem_comp_atom.pdbx_model_Cartn_z_ideal\n"
      "C1 C 0 0 0 0\nC2 C 0 1.5 0 0\nO O 0 2 1.2 0\n#\nloop_\n_chem_comp_bond.atom_id_1\n_chem_comp_bond.atom_id_2\n"
      "_chem_comp_bond.value_order\nC1 C2 SING\nC2 O SING\n#\n");

  // 2. a declared bond from Asp21's OD1 to a calcium: OpenFold3 drops a bond to a metal before tokenising and joins
  // atomised tokens alone, so openbind0 keeps the Asp as one token and carries no token bond to the calcium (kept, it
  // collapsed the Asp). AlphaFold 3 keeps it, one way, as its own featuriser does
  {
    const std::string protein = "MADQLTEEQIAEFKEAFSLFD";   // (D21 is the bonded residue)
    auto job = [&](const std::string& code, const std::string& atom) {
      return "--job=" + write("bond-" + code + ".json",
          R"({"name":"b","dialect":"alphafold3","version":2,"modelSeeds":[1],"sequences":[{"protein":{"id":"A","sequence":")" +
          protein + R"("}},{"ligand":{"id":"B","ccdCodes":[")" + code + R"("]}}],"bondedAtomPairs":[[["A",21,"OD1"],["B",1,")" +
          atom + R"("]]]})");
    };
    auto run = [&](const std::string& family, const std::string& jobFlag) {
      return exportAf3(Args(Flags{jobFlag, ccd, "--family=" + family, "--no-weights"})).entries;
    };
    const auto metal = run("openbind0", job("CA", "CA"));
    assert(values<int>(metal, "batch.asymId").size() == 22);                  // (21 residue tokens and the calcium)
    assert(tokenBonds(metal, 22).empty());
    const auto af3 = run("alphafold3", job("CA", "CA"));
    assert((tokenBonds(af3, 22) == std::vector<std::pair<int, int>>{{20, 21}}));
    // (a bond to a non-metal still atomises the Asp - eight atom tokens - and bonds OD1 to C1 both ways)
    const auto organic = run("openbind0", job("EOH", "C1"));
    const int tokens = (int)values<int>(organic, "batch.asymId").size();
    assert(tokens == 20 + 8 + 3);
    const auto bonds = tokenBonds(organic, tokens);
    assert(std::count(bonds.begin(), bonds.end(), std::make_pair(20 + 6, 28)) == 1);   // (Asp N CA C O CB CG OD1 OD2)
    assert(std::count(bonds.begin(), bonds.end(), std::make_pair(28, 20 + 6)) == 1);
  }

  // 5. a ColabFold complex A3M that is all paired block, with no ">101" unpaired block: each row keeps its partner
  // (GGGG with HHHH), where it was read as one unpaired text and each chain's rows deduplicated apart
  {
    const std::string a3m = "--a3m=" + write("paired.a3m",
        "#4,4\t1,1\n>101\t102\nAAAACCCC\n>a\ta\nDDDDEEEE\n>b\tb\nDDDDFFFF\n>c\tc\nGGGGHHHH\n");
    for (const char* family : {"openbind0", "alphafold3"}) {
      const auto e = exportAf3(Args(Flags{"--sequence=AAAA:CCCC", a3m, std::string("--family=") + family, "--no-weights"})).entries;
      const auto packed = values<int>(e, "batch.msaPacked");
      std::vector<std::string> rows;
      for (size_t r = 0; r * 8 < packed.size(); ++r) {
        std::string row;
        for (int c = 0; c < 8; ++c) row += "ARNDCQEGHILKMFPSTWYVX-"[packed[r * 8 + c] & 255];
        rows.push_back(row);
      }
      for (const char* pair : {"DDDDEEEE", "DDDDFFFF", "GGGGHHHH"})
        assert(std::count(rows.begin(), rows.end(), std::string(pair)) == 1);
      for (const auto& row : rows) assert(row == "AAAACCCC" || row.substr(0, 4) != "----" && row.substr(4) != "----");
    }
  }

  // 11. an alignment saved on Windows reads as its twin: "\r" hid the markers of its blocks (">101"), and the pairing went
  {
    const std::string blocks[2] = {"#4,4\t1,1\n>101\t102\nAAAACCCC\n>a\ta\nDDDDEEEE\n>b\tb\nDDDDFFFF\n>c\tc\nGGGGHHHH\n",
        "#4,4\t1,1\n>101\t102\nAAAACCCC\n>a\ta\nDDDDEEEE\n>101\nAAAA----\n>d\nKKKK----\n>102\n----CCCC\n>e\n----LLLL\n"};
    for (const std::string& lfText : blocks) {
      std::string windows;
      for (char c : lfText) { if (c == '\n') windows += '\r'; windows += c; }
      for (const char* family : {"openbind0", "boltz2"}) {
        std::vector<std::vector<int>> packed;
        for (const std::string& text : {lfText, windows})
          packed.push_back(values<int>(exportAf3(Args(Flags{"--sequence=AAAA:CCCC", "--a3m=" + write("ends.a3m", text),
              std::string("--family=") + family, "--no-weights"})).entries, "batch.msaPacked"));
        assert(!packed[0].empty() && packed[0] == packed[1]);
      }
    }
    assert(readAlignment(write("ends.a3m", ">q\r\nA\rC\r\n")) == ">q\nA\rC\n" && readAlignment(write("ends.a3m", "")).empty());
  }

  // 6. a ligand appended on the command line to a job whose protein is chain B: it takes the first id no job chain
  // holds (A), where its positional id (B) wrote it into the protein's chain
  {
    const std::string jobFlag = "--job=" + write("ubq.json",
        R"({"name":"u","dialect":"alphafold3","version":2,"modelSeeds":[1],"sequences":[{"protein":{"id":"B","sequence":"MQIFVK"}}]})");
    const auto af3 = exportAf3(Args(Flags{jobFlag, ccd, "--ligands=CA", "--family=openbind0", "--no-weights"}));
    assert((af3.chainIds == std::vector<std::string>{"B", "A"}));
    const auto two = exportAf3(Args(Flags{jobFlag, ccd, "--ligands=CA,CA", "--smiles=CCO", "--family=alphafold3", "--no-weights"}));
    assert((two.chainIds == std::vector<std::string>{"B", "A", "C", "D"}));
    const auto ef2 = exportEsmfold2(Args(Flags{(dir / "ef2").string(), jobFlag, ccd, "--ligands=CA", "--no-weights"}));
    assert((ef2.chainIds == std::vector<std::string>{"B", "A"}));
    // (no job: every chain is named by its position, which collides with nothing)
    const auto plain = exportAf3(Args(Flags{"--sequence=MQIFVK", ccd, "--ligands=CA", "--family=alphafold3", "--no-weights"}));
    assert(plain.chainIds.empty());
  }
  // A standard linear RNA link stays implicit. The closing link needs two atomized ends.
  {
    const auto job = write("ring.json", R"({"name":"ring","dialect":"alphafold3","version":4,"modelSeeds":[1],
        "_bondsAreTopology":true,"sequences":[{"rna":{"id":"A","sequence":"ACGU"}}],
        "bondedAtomPairs":[[["A",2,"P"],["A",1,"O3'"]],[["A",4,"O3'"],["A",1,"P"]]],
        "bondedAtomTypes":["covale","covale"],"bondedAtomOrders":["sing","sing"]})");
    const auto out = exportAf3(Args(Flags{"--job=" + job, "--family=openbind0", "--annotated-topology", "--no-weights"}));
    const auto r = values<int>(out.entries, "batch.residueIndex");
    for (int i : {1, 4}) assert(std::count(r.begin(), r.end(), i) > 1);
    for (int i : {2, 3}) assert(std::count(r.begin(), r.end(), i) == 1);
    const auto edges = tokenBonds(out.entries, (int)r.size());
    assert(std::any_of(edges.begin(), edges.end(), [&](auto e) { return r[e.first] == 4 && r[e.second] == 1; }));
  }
  {
    ComponentSource cs{Args(Flags{})};
    cs.rdkitBonds = true;
    cs.addUserCcd("data_AR6\n_chem_comp.id AR6\n_chem_comp.type NON-POLYMER\nloop_\n_chem_comp_atom.atom_id\n"
        "_chem_comp_atom.type_symbol\n_chem_comp_atom.pdbx_model_Cartn_x_ideal\n_chem_comp_atom.pdbx_model_Cartn_y_ideal\n"
        "_chem_comp_atom.pdbx_model_Cartn_z_ideal\nC1 C 1 0 0\nC2 C 1 1 0\nC3 C 0 1 0\nC4 C -1 0 0\nC5 C -1 -1 0\nC6 C 0 -1 0\n"
        "#\nloop_\n_chem_comp_bond.atom_id_1\n_chem_comp_bond.atom_id_2\n_chem_comp_bond.value_order\n"
        "C1 C2 AROM\nC2 C3 AROM\nC3 C4 AROM\nC4 C5 AROM\nC5 C6 AROM\nC6 C1 AROM\n#\n");
    const auto ring = cs.get("AR6");
    assert(ring.bonds.size() == 6);
    for (const auto& b : ring.bonds) assert(b.order == 4);
  }
  {
    const std::string msa = ">q\nACD\n>hit\nA.b.CD\n";
    write("dots.a3m", msa);
    Json j = parseJobJson(R"({"unpairedMsa":null,"unpairedMsaPath":"dots.a3m","pairedMsa":"x","pairedMsaPath":null})");
    input::fileField(j, "unpairedMsa", "unpairedMsaPath", dir / "job.json");
    input::fileField(j, "pairedMsa", "pairedMsaPath", dir / "job.json");
    assert(j.get("unpairedMsa")->s == msa && j.get("pairedMsa")->s == "x" && !j.get("pairedMsaPath"));
    input::validateMsa(msa, 3, "unpairedMsa");
    const auto a = parseA3m(msa);
    assert(a.sequences.at(1) == "ACD" && a.deletions.at(1) == std::vector<int>({0, 1, 0}));
    std::vector<std::vector<JobTemplate>> lifted;
    jobFromJson(R"({"name":"t","dialect":"alphafold3","version":4,"modelSeeds":[1],
        "sequences":[{"protein":{"id":"A","sequence":"ACD","templates":[{"mmcif":"data_t\n",
        "queryIndices":null,"templateIndices":null,"coordinateTarget":null}]}}]})", &lifted);
    assert(!lifted.at(0).at(0).hasMapping && !lifted.at(0).at(0).coordinateTarget);
  }
  // Only slots 1 and 3 emit atoms, numbered 1 and 2 respectively.
  {
    Batch b{};
    b.tokens = 1; b.dense = 4;
    b.asymId = {1}; b.residueIndex = {1}; b.residueOfToken = {0};
    b.predDenseAtomMask = {0, 1, 0, 1};
    b.refElement.assign(4, 6);
    b.displayAtomNameChars.assign(16, 0);
    b.displayAtomNameChars[4] = b.displayAtomNameChars[12] = 'C' - 32;
    b.modifiedSpans.push_back({0, 1, "MOD", 0, {}, {{0, 1, 1}, {1, 3, 1}, {2, 3, 1}}, true});
    const auto text = pdbText(b, std::vector<float>(12));
    assert(text.substr(text.find("CONECT")) == "CONECT    1    2\nCONECT    2    1\nEND\n");
  }
  std::cout << "featurise input regressions: ok\n";
  return 0;
}
