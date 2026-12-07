// tmva/confusion_matrix.C — for one specific (mode, bin, hyperparameter
// point), trains a single BDT and reports exact candidate counts:
//   a) how many candidates the trained BDT scores above/below a chosen
//      cut (predicted signal / predicted background)
//   b) how many candidates are actually signal / background by truth
//      label (the Signal*/Background* tree they came from)
// as a full 2x2 contingency table (TP/FP/TN/FN), for the train set, test
// set, and both combined -- a direct, literal sanity check, independent
// of the hyperparameter grid scan's saved metrics.
//
// This is intentionally self-contained (re-derives the split trees from
// the original candidates file via buildBdtSplitTrees, same as
// study_bdt_params.C) rather than depending on train_bdt_jetbins.C's
// twelve persisted models, so you can check an arbitrary hyperparameter
// point -- not just the ones already tuned/trained -- as a quick,
// representative one-off look.
//
// Usage (from the project root):
//   root -l -b -q 'tmva/confusion_matrix.C("data/candidates_inc_5_100.root","charge","jetPt1_20",600,4,0.1,0.1,0.0)'
//
// Arguments: inputName, mode, binTag, nTrees, maxDepth, minNodeSize
// (percent, matching study_bdt_params.C's convention), shrinkage,
// cutValue (BDT score threshold; TMVA Grad BDT scores are not bounded to
// [-1,1] the way AdaBoost scores are, so 0.0 is a reasonable round-number
// default, NOT a derived "optimal" cut -- pass a different value, e.g.
// one read off working_point_summary.csv, if you want a cut tied to a
// specific signal efficiency).
//
// Output: console table + one row per sample ("train"/"test"/"combined")
// appended/updated in data/confusion_summary.csv.

#include "../macros/bdtCommon.h"
#include "../macros/analysisUtils.h"

#include "TFile.h"
#include "TTree.h"
#include "TSystem.h"
#include "TCut.h"
#include "TMVA/Tools.h"
#include "TMVA/Factory.h"
#include "TMVA/DataLoader.h"
#include "TMVA/Reader.h"

#include <iomanip>
#include <iostream>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

namespace {

struct Tally {
    double tp = 0, fp = 0, tn = 0, fn = 0;             // raw counts
    double tpW = 0, fpW = 0, tnW = 0, fnW = 0;          // weight-summed

    void addSignal(bool predictedSignal, double w) {
        if (predictedSignal) { tp += 1; tpW += w; }
        else                 { fn += 1; fnW += w; }
    }
    void addBackground(bool predictedSignal, double w) {
        if (predictedSignal) { fp += 1; fpW += w; }
        else                 { tn += 1; tnW += w; }
    }
    void merge(const Tally& o) {
        tp += o.tp; fp += o.fp; tn += o.tn; fn += o.fn;
        tpW += o.tpW; fpW += o.fpW; tnW += o.tnW; fnW += o.fnW;
    }

    double totalSignal() const { return tp + fn; }
    double totalBackground() const { return fp + tn; }
    double predictedSignal() const { return tp + fp; }
    double predictedBackground() const { return fn + tn; }
    double effSignal() const { return totalSignal() > 0 ? tp / totalSignal() : -1.0; }
    double rejBackground() const { return totalBackground() > 0 ? tn / totalBackground() : -1.0; }
    double purity() const { return predictedSignal() > 0 ? tp / predictedSignal() : -1.0; }
    double accuracy() const {
        const double total = tp + fp + tn + fn;
        return total > 0 ? (tp + tn) / total : -1.0;
    }

    void print(const std::string& label) const {
        std::cout << "\n--- " << label << " ---\n"
                  << "                  Predicted signal   Predicted background\n"
                  << "True signal       " << std::setw(10) << tp
                  << "          " << std::setw(10) << fn << "\n"
                  << "True background   " << std::setw(10) << fp
                  << "          " << std::setw(10) << tn << "\n"
                  << "Total candidates: " << (tp + fp + tn + fn)
                  << "  (true signal=" << totalSignal() << ", true background="
                  << totalBackground() << ")\n"
                  << "Signal efficiency (TP/true-S): " << effSignal()
                  << "   Background rejection (TN/true-B): " << rejBackground() << "\n"
                  << "Purity (TP/pred-S): " << purity()
                  << "   Accuracy: " << accuracy() << "\n";
    }
};

// Reads `tree` entry by entry, evaluates the BDT via `reader`, and tallies
// into `t` as either addSignal or addBackground depending on `isSignalTree`.
void tally(TTree* tree, TMVA::Reader& reader,
          const std::vector<std::string>& variableNames,
          std::vector<Float_t>& values, double cutValue,
          bool isSignalTree, Tally& t) {
    std::vector<Float_t> branchVals(variableNames.size(), 0.f);
    Bool_t sameSignRaw = false;
    Float_t weight = 1.f;
    for (std::size_t i = 0; i < variableNames.size(); ++i) {
        if (variableNames[i] == "sameSign")
            tree->SetBranchAddress("sameSign", &sameSignRaw);
        else
            tree->SetBranchAddress(variableNames[i].c_str(), &branchVals[i]);
    }
    tree->SetBranchAddress("weight", &weight);

    for (Long64_t i = 0; i < tree->GetEntries(); ++i) {
        tree->GetEntry(i);
        for (std::size_t k = 0; k < variableNames.size(); ++k)
            values[k] = (variableNames[k] == "sameSign")
                      ? (sameSignRaw ? 1.f : 0.f) : branchVals[k];
        const double score = reader.EvaluateMVA(&values, "BDT");
        const bool predictedSignal = score > cutValue;
        if (isSignalTree) t.addSignal(predictedSignal, weight);
        else              t.addBackground(predictedSignal, weight);
    }
}

} // namespace

void confusion_matrix(const char* inputName, const char* mode, const char* binTag,
                      int nTrees, int maxDepth, double minNodeSize, double shrinkage,
                      double cutValue = 0.0,
                      const char* csvOut = "data/confusion_summary.csv") {
    const std::string modeStr = mode;
    if (!isValidBdtMode(modeStr)) {
        std::cerr << "ERROR: invalid mode \"" << mode << "\"\n"; return;
    }
    const JetBin* bin = findJetBin(binTag);
    if (!bin) { std::cerr << "ERROR: unknown bin tag \"" << binTag << "\"\n"; return; }

    TMVA::Tools::Instance();
    TFile input(inputName, "READ");
    TTree* src = nullptr; input.GetObject("Candidates", src);
    if (!src) { std::cerr << "No Candidates tree in " << inputName << "\n"; return; }

    BdtSplitTrees trees = buildBdtSplitTrees(src, modeStr, *bin, "data/scratch_confusion");

    const std::string model = "confmat_" + modeStr + "_" + std::string(binTag);
    const std::string outRootPath = "data/scratch_confusion/" + model + ".root";
    gSystem->mkdir("data/scratch_confusion", true);
    std::unique_ptr<TFile> out(TFile::Open(outRootPath.c_str(), "RECREATE"));
    const std::string dataName = "data/dataset_" + model;

    TMVA::DataLoader loader(dataName.c_str());
    const auto variableNames = buildVariableNames(modeStr);
    for (const auto& v : variableNames) loader.AddVariable(v.c_str(), 'F');
    loader.SetWeightExpression("weight");
    loader.AddSignalTree(trees.signalTrain, 1.0, TMVA::Types::kTraining);
    loader.AddSignalTree(trees.signalTest, 1.0, TMVA::Types::kTesting);
    loader.AddBackgroundTree(trees.backgroundTrain, 1.0, TMVA::Types::kTraining);
    loader.AddBackgroundTree(trees.backgroundTest, 1.0, TMVA::Types::kTesting);
    loader.PrepareTrainingAndTestTree(TCut(""), TCut(""), "NormMode=NumEvents:!V");

    std::ostringstream opt;
    opt << "!H:!V:NTrees=" << nTrees << ":MaxDepth=" << maxDepth
        << ":MinNodeSize=" << minNodeSize << "%:BoostType=Grad:Shrinkage="
        << shrinkage << ":nCuts=30";
    TMVA::Factory factory(model.c_str(), out.get(),
        "!V:Silent:!Color:!DrawProgressBar:AnalysisType=Classification");
    factory.BookMethod(&loader, TMVA::Types::kBDT, "BDT", opt.str().c_str());
    factory.TrainAllMethods();

    std::cout << "\n=== " << mode << " / " << binTag << "  NTrees=" << nTrees
              << " MaxDepth=" << maxDepth << " MinNodeSize=" << minNodeSize
              << "% Shrinkage=" << shrinkage << "  cut=" << cutValue << " ===\n";

    const std::string weightsFile = dataName + "/weights/" + model + "_BDT.weights.xml";
    TMVA::Reader reader("!Color:!Silent");
    std::vector<Float_t> values(variableNames.size(), 0.f);
    for (std::size_t i = 0; i < variableNames.size(); ++i)
        reader.AddVariable(variableNames[i].c_str(), &values[i]);
    reader.BookMVA("BDT", weightsFile.c_str());

    Tally trainTally, testTally;
    tally(trees.signalTrain, reader, variableNames, values, cutValue, true, trainTally);
    tally(trees.backgroundTrain, reader, variableNames, values, cutValue, false, trainTally);
    tally(trees.signalTest, reader, variableNames, values, cutValue, true, testTally);
    tally(trees.backgroundTest, reader, variableNames, values, cutValue, false, testTally);

    Tally combined = trainTally;
    combined.merge(testTally);

    trainTally.print("Train sample");
    testTally.print("Test sample");
    combined.print("Combined (train+test)");

    const std::string header =
        "mode,bin,nTrees,maxDepth,minNodeSize,shrinkage,cutValue,sample,"
        "TP_raw,FP_raw,TN_raw,FN_raw,TP_weighted,FP_weighted,TN_weighted,FN_weighted,"
        "effSignal,rejBackground,purity,accuracy";
    auto writeRow = [&](const std::string& sample, const Tally& t) {
        std::ostringstream row;
        row << mode << "," << binTag << "," << nTrees << "," << maxDepth << ","
            << minNodeSize << "," << shrinkage << "," << cutValue << "," << sample << ","
            << t.tp << "," << t.fp << "," << t.tn << "," << t.fn << ","
            << t.tpW << "," << t.fpW << "," << t.tnW << "," << t.fnW << ","
            << t.effSignal() << "," << t.rejBackground() << "," << t.purity() << ","
            << t.accuracy();
        upsertCsvRow(csvOut, header, row.str(), /*nKey=*/8);
    };
    writeRow("train", trainTally);
    writeRow("test", testTally);
    writeRow("combined", combined);

    std::cout << "\nSaved rows to " << csvOut << "\n";

    out->Close();
    trees.cleanup();
    gSystem->Unlink(outRootPath.c_str());
}