// classify_samesign.C
//
// For each trained BDT model, determine how many same-sign K-pi pairs
// (charge-forbidden as true D0 decays, so always background) get
// predicted as signal at a chosen working point, and reconstruct the
// invariant-mass spectrum of everything the classifier calls "signal"
// (true signal, same-sign background, opposite-sign background) to see
// whether the BDT implicitly recovers the D0 mass peak despite never
// being trained on mass directly (mass is explicitly excluded as an
// input feature in buildtree.cc).
//
// Usage:
//   root -l -b -q 'classify_samesign.C("data/candidates_inc_5_100.root","tmva",0.5)'
//
// Outputs:
//   <outDir>/plots/poster/samesign_misclassification.csv
//   <outDir>/plots/poster/mass_recon/mass_recon_<model>.png  (one per model)

#include "macros/bdtCommon.h"

#include "TFile.h"
#include "TTree.h"
#include "TSystem.h"
#include "TCanvas.h"
#include "TH1D.h"
#include "TLegend.h"
#include "TLine.h"
#include "TMVA/Reader.h"

#include <algorithm>
#include <fstream>
#include <functional>
#include <iostream>
#include <string>
#include <vector>

namespace {
const double kD0Mass = 1.86484; // GeV, PDG
} // namespace

void classify_samesign(const char* inputName = "data/candidates_inc_5_100.root",
                        const char* outDir = "tmva",
                        double effSTarget = 0.5) {

    TFile input(inputName, "READ");
    if (input.IsZombie()) {
        std::cerr << "ERROR: cannot open " << inputName << "\n";
        return;
    }
    TTree* src = nullptr;
    input.GetObject("Candidates", src);
    if (!src) {
        std::cerr << "ERROR: no Candidates tree in " << inputName << "\n";
        return;
    }

    int event = 0, isSignal = 0;
    float weight = 1.f, jetPt = 0.f, ptK = 0.f, mass = 0.f;
    bool sameSign = false;

    src->SetBranchAddress("event", &event);
    src->SetBranchAddress("isSignal", &isSignal);
    src->SetBranchAddress("weight", &weight);
    src->SetBranchAddress("jetPt", &jetPt);
    src->SetBranchAddress("ptK", &ptK);
    src->SetBranchAddress("sameSign", &sameSign);
    src->SetBranchAddress("mass", &mass);

    // All other input variables, bound generically by name. jetPt, ptK,
    // and sameSign are deliberately SKIPPED here -- they are already
    // bound above, and a second SetBranchAddress call on the same branch
    // silently overrides the first, which is exactly what broke this
    // macro the first time around (jetPt/ptK stayed frozen at 0, so the
    // preselection rejected every row).
    std::vector<std::string> allVars;
    for (const char* v : kInputVariables) allVars.push_back(v);

    std::vector<float> varBuf(allVars.size(), 0.f);
    for (std::size_t i = 0; i < allVars.size(); ++i) {
        if (allVars[i] == "sameSign" || allVars[i] == "jetPt" ||
            allVars[i] == "ptK")
            continue;
        src->SetBranchAddress(allVars[i].c_str(), &varBuf[i]);
    }

    const std::string plotDir = std::string(outDir) + "/plots/poster";
    const std::string massDir = plotDir + "/mass_recon";
    gSystem->mkdir(plotDir.c_str(), true);
    gSystem->mkdir(massDir.c_str(), true);

    const std::string csvName = plotDir + "/samesign_misclassification.csv";
    std::ofstream csv(csvName);
    csv << "mode,bin,cutScore,effS_target,nSigTrue_test,nBkgOS_test,nBkgSS_test,"
           "nPredSignal_total,fracOS_predicted_signal,fracSS_predicted_signal\n";

    for (const auto& bin : kJetBins) {
        for (const char* modeC : kModes) {
            const std::string mode = modeC;
            const std::string model = "BDT_" + mode + "_" + bin.tag;
            const std::string dataName = "data/dataset_" + model;
            const std::string weightsFile =
                dataName + "/weights/" + model + "_BDT.weights.xml";

            std::ifstream check(weightsFile);
            if (!check) {
                std::cerr << "WARNING: missing weights file for " << model
                          << "; skipping.\n";
                continue;
            }
            check.close();

            // Build the same variable list trainOne() used.
            std::vector<std::string> variableNames;
            for (const char* v : kInputVariables) {
                if (!includeFeature(mode, v)) continue;
                variableNames.push_back(v);
            }
            if (includeFeature(mode, "sameSign"))
                variableNames.push_back("sameSign");

            TMVA::Reader reader("!Color:!Silent");
            std::vector<Float_t> readerVals(variableNames.size(), 0.f);
            for (std::size_t i = 0; i < variableNames.size(); ++i)
                reader.AddVariable(variableNames[i].c_str(), &readerVals[i]);
            reader.BookMVA("BDT", weightsFile.c_str());

            // Map each reader variable to its varBuf index, for the
            // variables that go through the generic buffer (i.e.
            // everything except jetPt/ptK/sameSign, which are read
            // directly from the dedicated variables below).
            std::vector<int> srcIndex(variableNames.size(), -1);
            for (std::size_t i = 0; i < variableNames.size(); ++i) {
                if (variableNames[i] == "sameSign" ||
                    variableNames[i] == "jetPt" ||
                    variableNames[i] == "ptK")
                    continue;
                auto it = std::find(allVars.begin(), allVars.end(), variableNames[i]);
                srcIndex[i] = static_cast<int>(it - allVars.begin());
            }

            struct Row { float score; float mass; int isSignal; bool sameSign; };
            std::vector<Row> testRows;
            testRows.reserve(200000);

            const Long64_t nEntries = src->GetEntries();
            for (Long64_t i = 0; i < nEntries; ++i) {
                src->GetEntry(i);
                if (!passesBdtCut(mode, bin, jetPt, sameSign, ptK)) continue;
                if (event % 5 != 0) continue; // test split only

                for (std::size_t k = 0; k < variableNames.size(); ++k) {
                    const std::string& name = variableNames[k];
                    if (name == "sameSign")
                        readerVals[k] = sameSign ? 1.f : 0.f;
                    else if (name == "jetPt")
                        readerVals[k] = jetPt;
                    else if (name == "ptK")
                        readerVals[k] = ptK;
                    else
                        readerVals[k] = varBuf[srcIndex[k]];
                }
                const float score =
                    static_cast<float>(reader.EvaluateMVA(readerVals, "BDT"));
                testRows.push_back({score, mass, isSignal, sameSign});
            }

            if (testRows.empty()) {
                std::cerr << "WARNING: no test rows passed preselection for "
                          << model << "; skipping.\n";
                continue;
            }

            // Calibrate cut to the target signal efficiency using TRUE
            // signal test-set scores.
            std::vector<float> sigScores;
            for (const auto& r : testRows)
                if (r.isSignal) sigScores.push_back(r.score);
            std::sort(sigScores.begin(), sigScores.end(), std::greater<float>());

            if (sigScores.empty()) {
                std::cerr << "WARNING: no true-signal test rows for " << model
                          << "; skipping.\n";
                continue;
            }
            const std::size_t cutIdx = static_cast<std::size_t>(
                std::min<double>(sigScores.size() - 1,
                                  effSTarget * sigScores.size()));
            const float cutScore = sigScores[cutIdx];

            long long nSigTrue = 0, nBkgOS = 0, nBkgSS = 0;
            long long nPredTotal = 0, nPredFromOS = 0, nPredFromSS = 0;

            TH1D hSig("hSig", "", 60, 1.6, 2.1);
            TH1D hBkgOS("hBkgOS", "", 60, 1.6, 2.1);
            TH1D hBkgSS("hBkgSS", "", 60, 1.6, 2.1);
            hSig.SetDirectory(nullptr);
            hBkgOS.SetDirectory(nullptr);
            hBkgSS.SetDirectory(nullptr);

            for (const auto& r : testRows) {
                if (r.isSignal) ++nSigTrue;
                else if (r.sameSign) ++nBkgSS;
                else ++nBkgOS;

                if (r.score < cutScore) continue; // not predicted signal
                ++nPredTotal;

                if (r.isSignal) {
                    hSig.Fill(r.mass);
                } else if (r.sameSign) {
                    ++nPredFromSS;
                    hBkgSS.Fill(r.mass);
                } else {
                    ++nPredFromOS;
                    hBkgOS.Fill(r.mass);
                }
            }

            const double fracOS = nBkgOS > 0
                ? static_cast<double>(nPredFromOS) / nBkgOS : 0.0;
            const double fracSS = nBkgSS > 0
                ? static_cast<double>(nPredFromSS) / nBkgSS : 0.0;

            csv << mode << "," << bin.tag << "," << cutScore << ","
                << effSTarget << "," << nSigTrue << "," << nBkgOS << ","
                << nBkgSS << "," << nPredTotal << "," << fracOS << ","
                << fracSS << "\n";

            std::cout << model << ": cut=" << cutScore
                      << "  same-sign predicted-signal rate="
                      << 100.0 * fracSS << "%"
                      << "  (opposite-sign rate=" << 100.0 * fracOS << "%)\n";

            TCanvas c(("c_mass_" + model).c_str(), "Mass reconstruction",
                      900, 700);
            hSig.SetLineColor(kBlue + 1);
            hSig.SetLineWidth(2);
            hBkgOS.SetLineColor(kGray + 2);
            hBkgOS.SetLineWidth(2);
            hBkgSS.SetLineColor(kRed + 1);
            hBkgSS.SetLineWidth(2);

            const double maxY = std::max({hSig.GetMaximum(),
                                          hBkgOS.GetMaximum(),
                                          hBkgSS.GetMaximum()});
            hSig.SetMaximum(maxY > 0 ? maxY * 1.3 : 1.0);
            hSig.SetMinimum(0.0);
            hSig.SetTitle((model +
                ";K-#pi invariant mass [GeV/c^{2}];Candidates predicted signal").c_str());
            hSig.Draw("hist");
            hBkgOS.Draw("hist same");
            hBkgSS.Draw("hist same");

            TLine line(kD0Mass, 0, kD0Mass, maxY * 1.3);
            line.SetLineStyle(2);
            line.SetLineColor(kBlack);
            line.Draw();

            TLegend leg(0.6, 0.7, 0.9, 0.9);
            leg.AddEntry(&hSig, "True signal", "l");
            leg.AddEntry(&hBkgOS, "Opposite-sign bkg", "l");
            leg.AddEntry(&hBkgSS, "Same-sign bkg", "l");
            leg.AddEntry(&line, "PDG D^{0} mass", "l");
            leg.SetBorderSize(0);
            leg.Draw();

            c.SaveAs((massDir + "/mass_recon_" + model + ".png").c_str());
        }
    }

    csv.close();
    std::cout << "\nWrote " << csvName << "\n"
              << "Wrote mass-reconstruction plots to " << massDir << "/\n";
}