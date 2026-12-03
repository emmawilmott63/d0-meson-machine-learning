// macros/study_bdt_params.C — grid scan over BDT hyperparameters for one
// (mode, jetBin) combination.
//
// Grid:
//   MaxDepth    : 2, 3, 4, 5, 6
//   MinNodeSize : 0.5%, 0.1%, 0.01%
//   Shrinkage   : 0.05, 0.10, 0.20
//   NTrees      : 300, 600, 900
//   => 5 * 3 * 3 * 3 = 135 trainings per (mode, bin) call
//
// Results are appended/updated in a CSV via upsertCsvRow (analysisUtils.h),
// keyed on the first 6 fields (mode, bin, nTrees, maxDepth, minNodeSize,
// shrinkage) so reruns update existing rows instead of duplicating them.
//
// Usage (from the project root):
//   root -l -b -q 'macros/study_bdt_params.C("data/candidates_inc_5_100.root","inclusive","jetPt1_20")'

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
const char* vars[] = {
    "pxK","pyK","pzK","pxPi","pyPi","pzPi","ptK","ptPi","ptHard","ptSoft",
    "ptSum","ptBalance","etaK","etaPi","dEta","dPhi","dR","openAngle",
    "pairPt","pairEta","cosThetaStar","jetPt","jetEta","jetMass","zJet",
    "dRJet","isoRel02","isoRel03","isoRel","isoRel06","isoNeutralRel",
    "nCharged","nJets","sphericityT","thrustT"
};

// Trapezoidal-rule AUC from TMVA's MVA response histograms.
double computeAUC(TH1* hS, TH1* hB) {
    if (!hS || !hB) return -1.0;
    const int nb = hS->GetNbinsX();
    const double totalS = hS->Integral(0, nb + 1), totalB = hB->Integral(0, nb + 1);
    if (totalS <= 0 || totalB <= 0) return 0.5;
    double auc = 0.0, prevEffS = 1.0, prevEffB = 1.0;
    for (int cut = 1; cut <= nb + 1; ++cut) {
        const double effS = hS->Integral(cut, nb + 1) / totalS;
        const double effB = hB->Integral(cut, nb + 1) / totalB;
        auc += std::abs(prevEffS - effS) * (prevEffB + effB) / 2.0;
        prevEffS = effS; prevEffB = effB;
    }
    return auc;
}

} // namespace

void study_bdt_params(const char* inputName, const char* mode, const char* binTag,
                      const char* csvOut = "data/bdt_param_scan.csv") {

    TMVA::Tools::Instance();
    TFile input(inputName, "READ");
    TTree* src = nullptr; input.GetObject("Candidates", src);
    if (!src) { std::cerr << "No Candidates tree in " << inputName << "\n"; return; }

    const JetBin* bin = nullptr;
    for (const auto& b : bins) if (std::string(b.tag) == binTag) bin = &b;
    if (!bin) { std::cerr << "Unknown bin tag: " << binTag << "\n"; return; }
    const bool osOnly = (std::string(mode) == "OS");

    int event = 0, label = 0; float weight = 1.f, jetPt = 0.f; bool sameSign = false;
    src->SetBranchAddress("event", &event);
    src->SetBranchAddress("isSignal", &label);
    src->SetBranchAddress("weight", &weight);
    src->SetBranchAddress("jetPt", &jetPt);
    src->SetBranchAddress("sameSign", &sameSign);

    // FIX 1: detach the cloned trees from the (read-only) input file so
    // they are purely memory-resident. Without this, ROOT attaches them
    // to `input`'s directory, and once a branch's buffered data exceeds
    // its basket size, Fill() tries to flush to disk and fails because
    // the file was opened READ-only (TBranch::WriteBasketImpl failed).
    TTree* st = src->CloneTree(0); st->SetName("SignalTrain");     st->SetDirectory(nullptr);
    TTree* sv = src->CloneTree(0); sv->SetName("SignalTest");      sv->SetDirectory(nullptr);
    TTree* bt = src->CloneTree(0); bt->SetName("BackgroundTrain"); bt->SetDirectory(nullptr);
    TTree* bv = src->CloneTree(0); bv->SetName("BackgroundTest");  bv->SetDirectory(nullptr);

    for (Long64_t i = 0; i < src->GetEntries(); ++i) {
        src->GetEntry(i);
        if (jetPt < bin->low || jetPt >= bin->high || (osOnly && sameSign)) continue;
        const bool test = (event % 5 == 0);
        if (label) (test ? sv : st)->Fill(); else (test ? bv : bt)->Fill();
    }

    std::cout << "Loaded " << st->GetEntries() << "/" << sv->GetEntries()
               << " signal (train/test), " << bt->GetEntries() << "/" << bv->GetEntries()
               << " background (train/test) for " << mode << " " << binTag << "\n";

    // ---- The requested grid ----
    const std::vector<int>    maxDepths  = {2, 3, 4, 5, 6};
    const std::vector<double> minNodes   = {0.5, 0.1, 0.01};   // percent
    const std::vector<double> shrinkages = {0.05, 0.10, 0.20};
    const std::vector<int>    nTreesList = {300, 600, 900};

    const std::string header =
        "mode,bin,nTrees,maxDepth,minNodeSize,shrinkage,aucTrain,aucTest,gap";

    gSystem->mkdir("data/scan", true);
    int run = 0;
    const int total = (int)(maxDepths.size() * minNodes.size()
                            * shrinkages.size() * nTreesList.size());

    for (int md : maxDepths) {
    for (double mn : minNodes) {
    for (double sh : shrinkages) {
    for (int nt : nTreesList) {

        ++run;
        const std::string model = "scan_" + std::string(mode) + "_" + binTag
                                 + "_" + std::to_string(run);
        std::cout << "[" << run << "/" << total << "] " << model
                   << "  NTrees=" << nt << " MaxDepth=" << md
                   << " MinNodeSize=" << mn << "% Shrinkage=" << sh << "\n";

        std::unique_ptr<TFile> out(
            TFile::Open(("data/scan/" + model + ".root").c_str(), "RECREATE"));
        const std::string dataName = "data/dataset_" + model;
        TMVA::DataLoader loader(dataName.c_str());
        for (const char* v : vars) loader.AddVariable(v, 'F');
        if (!osOnly) loader.AddVariable("sameSign", 'F');
        loader.SetWeightExpression("weight");
        loader.AddSignalTree(st, 1.0, TMVA::Types::kTraining);
        loader.AddSignalTree(sv, 1.0, TMVA::Types::kTesting);
        loader.AddBackgroundTree(bt, 1.0, TMVA::Types::kTraining);
        loader.AddBackgroundTree(bv, 1.0, TMVA::Types::kTesting);
        loader.PrepareTrainingAndTestTree(TCut(""), TCut(""), "NormMode=NumEvents:!V");

        std::ostringstream opt;
        opt << "!H:!V:NTrees=" << nt << ":MaxDepth=" << md
            << ":MinNodeSize=" << mn << "%:BoostType=Grad:Shrinkage=" << sh
            << ":nCuts=30";

        // FIX 2: Silent on, Color off -> each run logs a handful of lines
        // instead of the full ~36x36 correlation matrix dump (x2) per run.
        TMVA::Factory factory(model.c_str(), out.get(),
            "!V:Silent:!Color:!DrawProgressBar:AnalysisType=Classification");
        factory.BookMethod(&loader, TMVA::Types::kBDT, "BDT", opt.str().c_str());
        factory.TrainAllMethods();
        factory.TestAllMethods();
        factory.EvaluateAllMethods();   // FIX 3: generates MVA_BDT_Train_S/B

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
        gSystem->Unlink(("data/scan/" + model + ".root").c_str()); // comment out to keep per-run root files

    }}}}

    delete st; delete sv; delete bt; delete bv;
    std::cout << "\nScan complete for " << mode << " " << binTag
               << " -> " << csvOut << "\n";
}