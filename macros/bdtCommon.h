#ifndef BDT_COMMON_H
#define BDT_COMMON_H

// Shared BDT preselection-mode logic, feature list, jet-pT bins, AUC
// computation, and split-tree helpers used by train_bdt_jetbins.C,
// features_jetbins.cc, and study_bdt_params.C (and any future BDT
// macro). Keeping this in one place means the mode definitions, the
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

// Four preselection/feature-ablation modes, used to study whether charge
// and kinematic information compete for importance in the BDT, and
// whether suppressing one lets the model lean harder on the other:
//   inclusive        : no cut beyond the jet-pT bin edges; full feature set.
//   charge            : opposite-sign-only cut (reject sameSign); sameSign
//                       dropped as a feature (constant after the cut).
//                       Full ablation of charge information.
//   kinematic         : ptK > kPtKThresholdGeV cut, no charge cut; full
//                       feature set kept. This is a SAMPLE-DIFFICULTY
//                       change (narrows the pT range, removing the easy
//                       low-pT background), not a feature ablation --
//                       ptK itself and every other kinematic variable
//                       stay available to the BDT.
//   kinematics-blind  : same cut as inclusive (no ptK restriction); the
//                       six pT-magnitude variables (ptK, ptPi, ptHard,
//                       ptSoft, ptSum, ptBalance) are dropped from the
//                       feature list. This is the mirror of "charge" --
//                       a true feature-removal ablation of the
//                       kinematic-magnitude axis, keeping sameSign.
inline const char* kModes[] = {"inclusive", "charge", "kinematic", "kinematics-blind"};

inline const char* kInputVariables[] = {
    "pxK","pyK","pzK","pxPi","pyPi","pzPi","ptK","ptPi","ptHard","ptSoft",
    "ptSum","ptBalance","etaK","etaPi","dEta","dPhi","dR","openAngle",
    "pairPt","pairEta","cosThetaStar","jetPt","jetEta","jetMass","zJet",
    "dRJet","isoRel02","isoRel03","isoRel","isoRel06","isoNeutralRel",
    "nCharged","nJets","sphericityT","thrustT"
};

// The pT-magnitude cluster blinded in "kinematics-blind" mode. Angular/
// directional kinematic variables (etaK, dR, openAngle, cosThetaStar,
// ...) are deliberately NOT included here -- the point is to blind the
// pT-magnitude axis specifically, not all kinematics.
inline const char* kPtMagnitudeVariables[] = {
    "ptK", "ptPi", "ptHard", "ptSoft", "ptSum", "ptBalance"
};

inline bool isPtMagnitudeVariable(const std::string& name) {
    for (const char* v : kPtMagnitudeVariables)
        if (name == v) return true;
    return false;
}

inline bool isValidBdtMode(const std::string& mode) {
    return mode == "inclusive" || mode == "charge" || mode == "kinematic" ||
           mode == "kinematics-blind";
}

// Returns the JetBin matching `tag`, or nullptr if not found.
inline const JetBin* findJetBin(const std::string& tag) {
    for (const auto& b : kJetBins)
        if (tag == b.tag) return &b;
    return nullptr;
}

// Preselection cut shared by every BDT training/scan macro.
//   inclusive, kinematics-blind : no cut beyond the jet-pT bin edges
//   charge                      : opposite-sign only (reject sameSign)
//   kinematic                   : ptK > kPtKThresholdGeV (no charge cut)
// "kinematics-blind" intentionally shares inclusive's cut -- its
// manipulation is entirely in which features the BDT is allowed to see
// (includeFeature below), not in which candidates are selected.
inline bool passesBdtCut(const std::string& mode, const JetBin& bin,
                         float jetPt, bool sameSign, float ptK) {
    if (jetPt < bin.low || jetPt >= bin.high) return false;
    if (mode == "charge" && sameSign) return false;
    if (mode == "kinematic" && !(ptK > kPtKThresholdGeV)) return false;
    return true;
}


// Returns true if `variable` should be included as a BDT input feature
// (or plotted/scored as an "active" feature in features_jetbins.cc) for
// `mode`. Two independent exclusions:
//   "charge" mode excludes sameSign: the preselection cut has already
//     forced it to a constant value, so it carries zero information.
//   "kinematics-blind" mode excludes the six pT-magnitude variables
//     (see kPtMagnitudeVariables), regardless of what the cut allows
//     through -- this is the feature ablation that mode exists to test.
// Everything else (any variable, in "inclusive"/"kinematic" mode) is
// included.
inline bool includeFeature(const std::string& mode, const std::string& variable) {
    if (mode == "charge" && variable == "sameSign") return false;
    if (mode == "kinematics-blind" && isPtMagnitudeVariable(variable)) return false;
    return true;
}

// Reconstructs the exact ordered list of BDT input variables for `mode`,
// matching the AddVariable() call order used by trainOne() in
// train_bdt_jetbins.C and the scan loop in study_bdt_params.C (kept here
// as the single source of truth so confusion_matrix.C / trace_splits.C
// can map a TMVA weights-file variable index back to a name without
// duplicating -- and risking drifting out of sync with -- that ordering).
inline std::vector<std::string> buildVariableNames(const std::string& mode) {
    std::vector<std::string> names;
    for (const char* v : kInputVariables)
        if (includeFeature(mode, v)) names.emplace_back(v);
    if (includeFeature(mode, "sameSign")) names.emplace_back("sameSign");
    return names;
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