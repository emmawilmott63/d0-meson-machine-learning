// macros/study_bdt_params.C — hyperparameter scan for one (mode, jet-pT bin)
// combination. mode is one of "inclusive", "charge", "kinematic".
//
// NOTE: uses SetDirectory(nullptr) for the split trees, same as before.
// This is the pattern flagged as a likely cause of the Fill() segfault on
// large datasets -- the scratch-file fix is deferred per your request and
// has NOT been applied here yet.
//
// Usage (from the project root):
//   root -l -b -q 'macros/study_bdt_params.C("data/candidates_inc_5_100.root","charge","jetPt1_20")'

#include "analysisUtils.h"
#include "TFile.h"
#include "TTree.h"
#include "TH1.h"
#include "TSystem.h"
#include "TCut.h"
#include "TMVA/Tools.h"
#include "TMVA/Factory.h"
#include "TMVA/DataLoader.h"

#include <vector>
#include <string>
#include <sstream>
#include <memory>
#include <iostream>

namespace {

struct JetBin { const char* tag; float low, high; };
const JetBin bins[] = {
    {"jetPt1_20", 1.f, 20.f}, {"jetPt20_30", 20.f, 30.f}, {"jetPt30plus", 30.f, 1.e30f}
};
// Duplicated from train_bdt_jetbins.C -- see note at the end of this reply
// about centralizing this if it's worth it for you.
constexpr float kPtKThresholdGeV = 5.0f;

const char* vars[] = {
    "pxK","pyK","pzK","pxPi","pyPi","pzPi","ptK","ptPi","ptHard","ptSoft",
    "ptSum","ptBalance","etaK","etaPi","dEta","dPhi","dR","openAngle",
    "pairPt","pairEta","cosThetaStar","jetPt","jetEta","jetMass","zJet",
    "dRJet","isoRel02","isoRel03","isoRel","isoRel06","isoNeutralRel",
    "nCharged","nJets","sphericityT","thrustT"
};

// AUC = area under TPR(FPR): integrate signal efficiency (TPR) with
// respect to background efficiency (FPR). (Corrected trapezoid version.)
double computeAUC(TH1* hS, TH1* hB) {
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

} // namespace

void study_bdt_params(const char* inputName, const char* mode, const char* binTag,
                      const char* csvOut = "data/bdt_param_scan.csv") {

    const std::string modeStr = mode;
    const bool isCharge    = (modeStr == "charge");
    const bool isKinematic = (modeStr == "kinematic");
    if (!isCharge && !isKinematic && modeStr != "inclusive") {
        std::cerr << "ERROR: mode must be \"inclusive\", \"charge\", or \"kinematic\" (got \""
                   << mode << "\")\n";
        return;
    }

    const JetBin* bin = nullptr;
    for (const auto& b : bins) if (std::string(b.tag) == binTag) { bin = &b; break; }
    if (!bin) { std::cerr << "ERROR: unknown bin tag \"" << binTag << "\"\n"; return; }

    TMVA::Tools::Instance();
    TFile input(inputName, "READ");
    TTree* src = nullptr; input.GetObject("Candidates", src);
    if (!src) { std::cerr << "No Candidates tree in " << inputName << "\n"; return; }

    const std::vector<int>    nTreesList  = {300, 600, 900};
    const std::vector<int>    maxDepths   = {2, 3, 4, 5, 6};
    const std::vector<double> minNodes    = {0.01, 0.1, 0.5};
    const std::vector<double> shrinkages  = {0.05, 0.1, 0.2};

    int event = 0, label = 0; float weight = 1.f, jetPt = 0.f, ptK = 0.f; bool sameSign = false;
    src->SetBranchAddress("event", &event);
    src->SetBranchAddress("isSignal", &label);
    src->SetBranchAddress("weight", &weight);
    src->SetBranchAddress("jetPt", &jetPt);
    src->SetBranchAddress("sameSign", &sameSign);
    src->SetBranchAddress("ptK", &ptK);

    TTree* st = src->CloneTree(0); st->SetName("SignalTrain");     st->SetDirectory(nullptr);
    TTree* sv = src->CloneTree(0); sv->SetName("SignalTest");      sv->SetDirectory(nullptr);
    TTree* bt = src->CloneTree(0); bt->SetName("BackgroundTrain"); bt->SetDirectory(nullptr);
    TTree* bv = src->CloneTree(0); bv->SetName("BackgroundTest");  bv->SetDirectory(nullptr);

    for (Long64_t i = 0; i < src->GetEntries(); ++i) {
        src->GetEntry(i);
        if (jetPt < bin->low || jetPt >= bin->high) continue;
        if (isCharge && sameSign) continue;
        if (isKinematic && !(ptK > kPtKThresholdGeV)) continue;
        const bool test = (event % 5 == 0);
        if (label) (test ? sv : st)->Fill(); else (test ? bv : bt)->Fill();
    }

    std::cout << "=== " << mode << " / " << binTag << " === Loaded "
              << st->GetEntries() << "/" << sv->GetEntries() << " signal (train/test), "
              << bt->GetEntries() << "/" << bv->GetEntries() << " background (train/test)\n";

    gSystem->mkdir("data/scan", true);
    const std::string header =
        "mode,bin,nTrees,maxDepth,minNodeSize,shrinkage,aucTrain,aucTest,gap";

    const int total = (int)nTreesList.size() * (int)maxDepths.size()
                     * (int)minNodes.size() * (int)shrinkages.size();
    int run = 0;

    for (int nt : nTreesList) {
    for (int md : maxDepths) {
    for (double mn : minNodes) {
    for (double sh : shrinkages) {

        ++run;
        const std::string model = "scan_" + modeStr + "_" + std::string(binTag)
                                 + "_" + std::to_string(run);
        std::cout << "[" << run << "/" << total << "] " << model
                   << "  NTrees=" << nt << " MaxDepth=" << md
                   << " MinNodeSize=" << mn << "% Shrinkage=" << sh << "\n";

        std::unique_ptr<TFile> out(
            TFile::Open(("data/scan/" + model + ".root").c_str(), "RECREATE"));
        const std::string dataName = "data/dataset_" + model;
        TMVA::DataLoader loader(dataName.c_str());
        for (const char* v : vars) loader.AddVariable(v, 'F');
        if (!isCharge) loader.AddVariable("sameSign", 'F');
        loader.SetWeightExpression("weight");
        loader.AddSignalTree(st, 1.0, TMVA::Types::kTraining);
        loader.AddSignalTree(sv, 1.0, TMVA::Types::kTesting);
        loader.AddBackgroundTree(bt, 1.0, TMVA::Types::kTraining);
        loader.AddBackgroundTree(bv, 1.0, TMVA::Types::kTesting);
        loader.PrepareTrainingAndTestTree(TCut(""), TCut(""), "NormMode=NumEvents:!V");

        std::ostringstream opt;
        opt << "!H:!V:NTrees=" << nt << ":MaxDepth=" << md
            << ":MinNodeSize=" << mn << "%:BoostType=Grad:Shrinkage=" << sh << ":nCuts=30";

        TMVA::Factory factory(model.c_str(), out.get(),
            "!V:Silent:!Color:!DrawProgressBar:AnalysisType=Classification");
        factory.BookMethod(&loader, TMVA::Types::kBDT, "BDT", opt.str().c_str());
        factory.TrainAllMethods();
        factory.TestAllMethods();
        factory.EvaluateAllMethods();

        const double aucTest = factory.GetROCIntegral(&loader, "BDT");
        TH1* hTrS = (TH1*)out->Get((dataName + "/Method_BDT/BDT/MVA_BDT_Train_S").c_str());
        TH1* hTrB = (TH1*)out->Get((dataName + "/Method_BDT/BDT/MVA_BDT_Train_B").c_str());
        const double aucTrain = computeAUC(hTrS, hTrB);
        const double gap = (aucTrain >= 0) ? aucTrain - aucTest : -1.0;

        std::ostringstream row;
        row << mode << "," << binTag << "," << nt << "," << md << ","
            << mn << "," << sh << "," << aucTrain << "," << aucTest << "," << gap;
        upsertCsvRow(csvOut, header, row.str(), /*nKey=*/6);

        std::cout << "    -> AUC train=" << aucTrain << " test=" << aucTest
                   << " gap=" << gap << "\n";
        out->Close();
        gSystem->Unlink(("data/scan/" + model + ".root").c_str());

    }}}}

    delete st; delete sv; delete bt; delete bv;
    std::cout << "\nScan complete for " << mode << "/" << binTag << " -> " << csvOut << "\n";
}