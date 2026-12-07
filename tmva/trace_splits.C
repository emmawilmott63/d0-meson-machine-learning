// tmva/trace_splits.C — parses an already-trained BDT's TMVA weights XML
// and extracts every internal-node split: which tree (boosting
// iteration), at what depth, on which variable, with what cut value.
// Answers "when and how often are sameSign cuts being made" directly
// from the trained model's own structure, rather than inferring it from
// split-frequency importance alone (saveVariableImportance in
// train_bdt_jetbins.C already gives overall frequency; this gives WHERE
// in the tree and WHEN in the boosting sequence).
//
// Depends on a model already trained by train_bdt_jetbins.C (reads its
// persisted weights file; does not retrain).
//
// Usage (from the project root):
//   root -l -b -q 'tmva/trace_splits.C("inclusive","jetPt1_20")'
//   root -l -b -q 'tmva/trace_splits.C("kinematic","jetPt1_20")'
//
// Output:
//   tmva/plots/<model>/split_nodes.csv       every split node, full detail
//   tmva/plots/<model>/root_splits_by_tree.csv  depth==0 rows only
//   console summary: sameSign split count/frequency, root-split count,
//   mean depth of sameSign splits vs. all splits (if sameSign is a
//   feature for this mode -- it is not in "charge" mode, where it is
//   fully ablated, so this prints a note instead).

#include "../macros/bdtCommon.h"

#include "TSystem.h"

#include <fstream>
#include <iostream>
#include <regex>
#include <string>
#include <vector>

void trace_splits(const char* mode, const char* binTag, const char* modelOverride = nullptr) {
    const std::string modeStr = mode;
    if (!isValidBdtMode(modeStr)) {
        std::cerr << "ERROR: invalid mode \"" << mode << "\"\n"; return;
    }
    if (!findJetBin(binTag)) {
        std::cerr << "ERROR: unknown bin tag \"" << binTag << "\"\n"; return;
    }

    const std::string model = modelOverride ? modelOverride
                             : ("BDT_" + modeStr + "_" + std::string(binTag));
    const std::string weightsPath =
        "data/dataset_" + model + "/weights/" + model + "_BDT.weights.xml";

    std::ifstream xml(weightsPath);
    if (!xml) {
        std::cerr << "ERROR: cannot open " << weightsPath
                  << ". Has train_bdt_jetbins.C been run for this (mode, bin)?\n";
        return;
    }

    const auto variableNames = buildVariableNames(modeStr);
    const bool hasSameSign = includeFeature(modeStr, "sameSign");
    if (!hasSameSign)
        std::cout << "NOTE: \"sameSign\" is not a feature in mode \"" << modeStr
                  << "\" (fully ablated by the preselection cut) -- expect zero "
                     "sameSign splits below; this is expected, not an error.\n";

    const std::regex treeTagRe{R"REGEX(<BinaryTree[^>]*itree="(-?[0-9]+)")REGEX"};
    const std::regex depthRe{R"REGEX(depth="(-?[0-9]+)")REGEX"};
    const std::regex ivarRe{R"REGEX(IVar="(-?[0-9]+)")REGEX"};
    const std::regex cutRe{R"REGEX(Cut="([^"]+)")REGEX"};
    const std::regex ctypeRe{R"REGEX(cType="(-?[0-9]+)")REGEX"};

    gSystem->mkdir(("tmva/plots/" + model).c_str(), true);
    std::ofstream allOut("tmva/plots/" + model + "/split_nodes.csv");
    std::ofstream rootOut("tmva/plots/" + model + "/root_splits_by_tree.csv");
    allOut  << "itree,depth,ivar,variable,cut,ctype,nodeSeq\n";
    rootOut << "itree,ivar,variable,cut,ctype\n";

    int currentTree = -1;
    long nodeSeq = 0;
    long totalSplits = 0, sameSignSplits = 0, sameSignRootSplits = 0, totalRootSplits = 0;
    double sameSignDepthSum = 0.0, allDepthSum = 0.0;
    std::string line;

    while (std::getline(xml, line)) {
        std::smatch m;
        if (std::regex_search(line, m, treeTagRe)) {
            currentTree = std::stoi(m[1].str());
            continue;
        }
        if (line.find("IVar=") == std::string::npos) continue;

        int ivar = -1, depth = -1, ctype = -1;
        std::string cut = "";
        if (std::regex_search(line, m, ivarRe)) ivar = std::stoi(m[1].str());
        if (ivar < 0) continue; // leaf node, not a split

        if (std::regex_search(line, m, depthRe)) depth = std::stoi(m[1].str());
        if (std::regex_search(line, m, cutRe)) cut = m[1].str();
        if (std::regex_search(line, m, ctypeRe)) ctype = std::stoi(m[1].str());

        const std::string varName = (static_cast<std::size_t>(ivar) < variableNames.size())
                                   ? variableNames[ivar] : ("UNKNOWN_" + std::to_string(ivar));

        ++nodeSeq;
        ++totalSplits;
        allDepthSum += depth;
        allOut << currentTree << "," << depth << "," << ivar << "," << varName << ","
               << cut << "," << ctype << "," << nodeSeq << "\n";

        if (depth == 0) {
            ++totalRootSplits;
            rootOut << currentTree << "," << ivar << "," << varName << "," << cut << ","
                    << ctype << "\n";
            if (varName == "sameSign") ++sameSignRootSplits;
        }
        if (varName == "sameSign") {
            ++sameSignSplits;
            sameSignDepthSum += depth;
        }
    }

    allOut.close();
    rootOut.close();

    std::cout << "\n=== " << model << " split trace ===\n"
              << "Total internal-node splits parsed: " << totalSplits << "\n"
              << "Total trees (root splits found):   " << totalRootSplits << "\n"
              << "Mean depth, all splits:             "
              << (totalSplits > 0 ? allDepthSum / totalSplits : -1.0) << "\n";
    if (hasSameSign) {
        std::cout << "sameSign splits (any depth):        " << sameSignSplits
                  << "  (" << (totalSplits > 0 ? 100.0 * sameSignSplits / totalSplits : 0.0)
                  << "% of all splits)\n"
                  << "sameSign splits AT ROOT (depth 0):  " << sameSignRootSplits
                  << " / " << totalRootSplits << " trees  ("
                  << (totalRootSplits > 0 ? 100.0 * sameSignRootSplits / totalRootSplits : 0.0)
                  << "%)\n"
                  << "Mean depth of sameSign splits:      "
                  << (sameSignSplits > 0 ? sameSignDepthSum / sameSignSplits : -1.0)
                  << "  (lower = earlier/shallower than average)\n";
    }
    std::cout << "\nSaved tmva/plots/" << model << "/split_nodes.csv\n"
              << "Saved tmva/plots/" << model << "/root_splits_by_tree.csv\n";
}