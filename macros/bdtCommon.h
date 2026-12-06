#ifndef BDT_COMMON_H
#define BDT_COMMON_H

// Shared BDT preselection-mode logic, feature list, jet-pT bins, AUC
// computation, and split-tree helpers used by train_bdt_jetbins.C and
// study_bdt_params.C (and any future BDT macro). Keeping this in one
// place means the mode definitions (inclusive/charge/kinematic), the
// input-variable list, the jet-pT bin edges, and the ptK threshold only
// need to be edited here, not separately in every macro.

#include "TFile.h"
#include "TTree.h"
#include "TH1.h"
#include "TSystem.h"

#include <string>
#include <iostream>

struct JetBin { const char* tag; float low, high; };

inline const JetBin kJetBins[] = {
    {"jetPt1_20", 1.f, 20.f},
    {"jetPt20_30", 20.f, 30.f},
    {"jetPt30plus", 30.f, 1.e30f}
};

// Hardcoded per current request (ptK > 5 GeV/c defines "kinematic" mode).
// Revisit if a different cut value is needed, or promote to a function
// parameter later if you want to scan the threshold itself.
inline constexpr float kPtKThresholdGeV = 5.0f;

inline const char* kModes[] = {"inclusive", "charge", "kinematic"};

inline const char* kInputVariables[] = {
    "pxK","pyK","pzK","pxPi","pyPi","pzPi","ptK","ptPi","ptHard","ptSoft",
    "ptSum","ptBalance","etaK","etaPi","dEta","dPhi","dR","openAngle",
    "pairPt","pairEta","cosThetaStar","jetPt","jetEta","jetMass","zJet",
    "dRJet","isoRel02","isoRel03","isoRel","isoRel06","isoNeutralRel",
    "nCharged","nJets","sphericityT","thrustT"
};

inline bool isValidBdtMode(const std::string& mode) {
    return mode == "inclusive" || mode == "charge" || mode == "kinematic";
}

// Returns the JetBin matching `tag`, or nullptr if not found.
inline const JetBin* findJetBin(const std::string& tag) {
    for (const auto& b : kJetBins)
        if (tag == b.tag) return &b;
    return nullptr;
}

// Preselection cut shared by every BDT training/scan macro.
//   inclusive : no cut beyond the jet-pT bin edges
//   charge    : opposite-sign only (reject sameSign)
//   kinematic : ptK > kPtKThresholdGeV (no charge cut)
inline bool passesBdtCut(const std::string& mode, const JetBin& bin,
                         float jetPt, bool sameSign, float ptK) {
    if (jetPt < bin.low || jetPt >= bin.high) return false;
    if (mode == "charge" && sameSign) return false;
    if (mode == "kinematic" && !(ptK > kPtKThresholdGeV)) return false;
    return true;
}

// sameSign is excluded as an input feature only in "charge" mode, where
// the preselection cut has already forced it to a constant value and it
// carries zero information to the BDT. "kinematic" and "inclusive" both
// keep it as a feature.
inline bool includeSameSignFeature(const std::string& mode) {
    return mode != "charge";
}

// AUC = area under TPR(FPR): integrate signal efficiency (TPR) with
// respect to background efficiency (FPR), via the trapezoid rule, using
// TMVA's MVA response histograms.
inline double computeAUC(TH1* hS, TH1* hB) {
    if (!hS || !hB) return -1.0;
    const int nb = hS->GetNbinsX();
    const double totalS = hS->Integral(0, nb + 1), totalB = hB->Integral(0, nb + 1);
    if (totalS <= 0 || totalB <= 0) return 0.5;
    double auc = 0.0, prevEffS = 1.0, prevEffB = 1.0;
    for (int cut = 1; cut <= nb + 1; ++cut) {
        const double effS = hS->Integral(cut, nb + 1) / totalS;
        const double effB = hB->Integral(cut, nb + 1) / totalB;
        auc += std::abs(prevEffB - effB) * (prevEffS + effS) / 2.0;
        prevEffS = effS; prevEffB = effB;
    }
    return auc;
}

// Holds the four split trees for one (mode, bin) combination, plus the
// scratch TFile that backs them on disk.
//
// SEGFAULT FIX: a tree created with SetDirectory(nullptr) has no file to
// flush its baskets to, so all of its data must stay resident in memory.
// On a large enough input (e.g. the d0-bigdata dataset), the resulting
// basket buffers can grow past internal size assumptions and corrupt the
// heap -- this showed up as a segfault inside TTree::Fill() partway
// through filling a bin's split trees. Giving each set of split trees a
// real (temporary) scratch file to live in lets ROOT flush baskets to
// disk normally, the same as any ordinary TTree, avoiding the unbounded
// in-memory growth. The scratch file is deleted once training for that
// (mode, bin) is done, via cleanup() -- it is never meant to be kept.
struct BdtSplitTrees {
    TFile* scratch = nullptr;
    TTree* signalTrain = nullptr;
    TTree* signalTest = nullptr;
    TTree* backgroundTrain = nullptr;
    TTree* backgroundTest = nullptr;
    std::string scratchPath;

    // Call once after every config for this (mode, bin) has finished.
    void cleanup() {
        delete signalTrain; signalTrain = nullptr;
        delete signalTest; signalTest = nullptr;
        delete backgroundTrain; backgroundTrain = nullptr;
        delete backgroundTest; backgroundTest = nullptr;
        if (scratch) { scratch->Close(); delete scratch; scratch = nullptr; }
        if (!scratchPath.empty()) gSystem->Unlink(scratchPath.c_str());
    }
};

// Builds the four split trees (SignalTrain/Test, BackgroundTrain/Test) for
// one (mode, bin) combination by looping over `src` once, applying
// passesBdtCut() and an event%5 train/test split. Backed by a scratch
// TFile at <scratchDir>/_scratch_<mode>_<bin>.root -- see the SEGFAULT FIX
// note on BdtSplitTrees above.
//
// Required branches on `src`: event (int), isSignal (int), weight (float),
// jetPt (float), sameSign (bool), ptK (float).
inline BdtSplitTrees buildBdtSplitTrees(TTree* src, const std::string& mode,
                                        const JetBin& bin,
                                        const std::string& scratchDir = "data/scan") {
    BdtSplitTrees result;

    int event = 0, label = 0;
    float weight = 1.f, jetPt = 0.f, ptK = 0.f;
    bool sameSign = false;
    src->SetBranchAddress("event", &event);
    src->SetBranchAddress("isSignal", &label);
    src->SetBranchAddress("weight", &weight);
    src->SetBranchAddress("jetPt", &jetPt);
    src->SetBranchAddress("sameSign", &sameSign);
    src->SetBranchAddress("ptK", &ptK);

    gSystem->mkdir(scratchDir.c_str(), true);
    result.scratchPath = scratchDir + "/_scratch_" + mode + "_" + bin.tag + ".root";
    result.scratch = TFile::Open(result.scratchPath.c_str(), "RECREATE");

    result.signalTrain     = src->CloneTree(0);
    result.signalTest      = src->CloneTree(0);
    result.backgroundTrain = src->CloneTree(0);
    result.backgroundTest  = src->CloneTree(0);
    result.signalTrain->SetName("SignalTrain");         result.signalTrain->SetDirectory(result.scratch);
    result.signalTest->SetName("SignalTest");            result.signalTest->SetDirectory(result.scratch);
    result.backgroundTrain->SetName("BackgroundTrain");  result.backgroundTrain->SetDirectory(result.scratch);
    result.backgroundTest->SetName("BackgroundTest");    result.backgroundTest->SetDirectory(result.scratch);

    for (Long64_t i = 0; i < src->GetEntries(); ++i) {
        src->GetEntry(i);
        if (!passesBdtCut(mode, bin, jetPt, sameSign, ptK)) continue;
        const bool test = (event % 5 == 0);
        if (label) (test ? result.signalTest : result.signalTrain)->Fill();
        else       (test ? result.backgroundTest : result.backgroundTrain)->Fill();
    }

    std::cout << "=== " << mode << " / " << bin.tag << " === Loaded "
              << result.signalTrain->GetEntries() << "/" << result.signalTest->GetEntries()
              << " signal (train/test), " << result.backgroundTrain->GetEntries() << "/"
              << result.backgroundTest->GetEntries() << " background (train/test)\n";

    return result;
}

#endif