// macros/study_bdt_params.C — hyperparameter scan for one (mode, jet-pT
// bin) combination. mode is one of "inclusive", "charge", "kinematic"
// (cut definitions and input-variable list shared with
// train_bdt_jetbins.C via macros/bdtCommon.h).
//
// SEGFAULT FIX: the four split trees for this (mode, bin) combination are
// now built via bdtCommon.h's buildBdtSplitTrees(), which backs them with
// a scratch TFile instead of SetDirectory(nullptr). See the comment on
// BdtSplitTrees in macros/bdtCommon.h for the full explanation of why the
// old in-memory-only trees could corrupt the heap on a large input.
//
// Usage (from the project root):
//   root -l -b -q 'macros/study_bdt_params.C("data/candidates_inc_5_100.root","charge","jetPt1_20")'

#include "analysisUtils.h"
#include "bdtCommon.h"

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

void study_bdt_params(const char* inputName, const char* mode, const char* binTag,
                      const char* csvOut = "data/bdt_param_scan.csv") {

    const std::string modeStr = mode;
    if (!isValidBdtMode(modeStr)) {
        std::cerr << "ERROR: mode must be \"inclusive\", \"charge\", or \"kinematic\" (got \""
                   << mode << "\")\n";
        return;
    }

    const JetBin* bin = findJetBin(binTag);
    if (!bin) { std::cerr << "ERROR: unknown bin tag \"" << binTag << "\"\n"; return; }

    TMVA::Tools::Instance();
    TFile input(inputName, "READ");
    TTree* src = nullptr; input.GetObject("Candidates", src);
    if (!src) { std::cerr << "No Candidates tree in " << inputName << "\n"; return; }

    const std::vector<int>    nTreesList  = {300, 600, 900};
    const std::vector<int>    maxDepths   = {2, 4, 6};
    const std::vector<double> minNodes    = {0.01, 0.1, 1};
    const std::vector<double> shrinkages  = {0.01, 0.1, 0.5};

    // FIX applied here -- see macros/bdtCommon.h for details.
    BdtSplitTrees trees = buildBdtSplitTrees(src, modeStr, *bin);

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
        for (const char* v : kInputVariables)
            if (includeFeature(modeStr, v)) loader.AddVariable(v, 'F');
        if (includeFeature(modeStr, "sameSign")) loader.AddVariable("sameSign", 'F');
        loader.SetWeightExpression("weight");
        loader.AddSignalTree(trees.signalTrain, 1.0, TMVA::Types::kTraining);
        loader.AddSignalTree(trees.signalTest, 1.0, TMVA::Types::kTesting);
        loader.AddBackgroundTree(trees.backgroundTrain, 1.0, TMVA::Types::kTraining);
        loader.AddBackgroundTree(trees.backgroundTest, 1.0, TMVA::Types::kTesting);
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

    trees.cleanup(); // deletes the scratch file -- it's transient, not needed after the scan
    std::cout << "\nScan complete for " << mode << "/" << binTag << " -> " << csvOut << "\n";
}