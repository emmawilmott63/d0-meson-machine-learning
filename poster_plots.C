// tmva/poster_plots.C — poster figures built from the final, fully-
// trained models (tmva/BDT_<mode>_<bin>.root), produced by running
// train_bdt_jetbins.C first. Complements plot_bdt.C (which makes one
// set of diagnostic plots per model); this file makes the cross-mode
// comparison figures the poster's hypothesis actually needs.
//
// Usage (from the project root):
//   root -l -b -q 'tmva/poster_plots.C()'
//
// Output: tmva/plots/poster/
//   roc_overlay_<bin>.png                      4 modes overlaid, 1 per bin
//   importance_<modeA>_vs_<modeB>_<bin>.png     paired importance bars

#include "../macros/bdtCommon.h"

#include "TFile.h"
#include "TDirectory.h"
#include "TH1.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TStyle.h"
#include "TSystem.h"
#include "TParameter.h"

#include <algorithm>
#include <iostream>
#include <map>
#include <string>
#include <vector>

namespace {

void rocOverlay(const std::string& bin) {
    const int colors[] = {kBlue + 1, kRed + 1, kGreen + 2, kMagenta + 1};
    TCanvas c(("roc_overlay_" + bin).c_str(), "ROC overlay", 900, 750);
    TLegend leg(0.15, 0.15, 0.58, 0.37);

    bool first = true;
    int ci = 0;
    for (const char* mode : kModes) {
        const std::string model = std::string("BDT_") + mode + "_" + bin;
        const std::string path = "tmva/" + model + ".root";
        TFile f(path.c_str(), "READ");
        if (f.IsZombie()) {
            std::cerr << "Missing " << path << "; skipping in ROC overlay.\n";
            ++ci; continue;
        }
        const std::string dataset = "data/dataset_" + model + "/Method_BDT/BDT";
        TDirectory* dir = f.GetDirectory(dataset.c_str());
        if (!dir) {
            std::cerr << "No BDT dir in " << path << "; skipping.\n";
            ++ci; continue;
        }
        TH1* roc = nullptr;
        dir->GetObject("MVA_BDT_rejBvsS", roc);
        if (!roc) {
            std::cerr << "No ROC histogram in " << path << "; skipping.\n";
            ++ci; continue;
        }
        roc = (TH1*)roc->Clone((model + "_roc").c_str());
        roc->SetDirectory(nullptr);

        TParameter<Double_t>* aucPar = nullptr;
        f.GetObject("AUC_test", aucPar);
        const double auc = aucPar ? aucPar->GetVal() : -1.0;

        roc->SetLineColor(colors[ci % 4]);
        roc->SetLineWidth(3);
        if (first) {
            roc->SetTitle((bin + ": ROC curve by mode;Signal efficiency;"
                           "Background rejection").c_str());
            roc->Draw("HIST");
            first = false;
        } else {
            roc->Draw("HIST SAME");
        }

        char label[128];
        if (auc >= 0) snprintf(label, sizeof(label), "%s (AUC=%.3f)", mode, auc);
        else          snprintf(label, sizeof(label), "%s", mode);
        leg.AddEntry(roc, label, "l");
        ++ci;
    }
    leg.Draw();
    gSystem->mkdir("tmva/plots/poster", true);
    c.SaveAs(("tmva/plots/poster/roc_overlay_" + bin + ".png").c_str());
    std::cout << "Saved tmva/plots/poster/roc_overlay_" << bin << ".png\n";
}

// Reads the "VariableImportance" histogram (written by
// train_bdt_jetbins.C) from one model's output file, by variable name
// rather than bin index -- each model's own histogram is independently
// sorted, so bin index does NOT correspond to the same variable across
// two different models.
std::map<std::string, double> readImportance(const std::string& model) {
    std::map<std::string, double> out;
    const std::string path = "tmva/" + model + ".root";
    TFile f(path.c_str(), "READ");
    if (f.IsZombie()) {
        std::cerr << "Missing " << path << "; skipping in importance comparison.\n";
        return out;
    }
    TH1D* h = nullptr;
    f.GetObject("VariableImportance", h);
    if (!h) {
        std::cerr << "No VariableImportance histogram in " << path << "\n";
        return out;
    }
    for (int i = 1; i <= h->GetNbinsX(); ++i)
        out[h->GetXaxis()->GetBinLabel(i)] = h->GetBinContent(i);
    return out;
}

void importanceCompare(const std::string& modeA, const std::string& modeB,
                       const std::string& bin, int topN = 12) {
    const auto impA = readImportance("BDT_" + modeA + "_" + bin);
    const auto impB = readImportance("BDT_" + modeB + "_" + bin);
    if (impA.empty() || impB.empty()) return;

    auto get = [](const std::string& n, const std::map<std::string, double>& m) {
        auto it = m.find(n);
        return it != m.end() ? it->second : 0.0;
    };

    std::vector<std::string> names;
    for (auto& kv : impA) names.push_back(kv.first);
    for (auto& kv : impB) if (impA.find(kv.first) == impA.end()) names.push_back(kv.first);

    std::sort(names.begin(), names.end(), [&](const std::string& x, const std::string& y) {
        return std::max(get(x, impA), get(x, impB)) > std::max(get(y, impA), get(y, impB));
    });
    if ((int)names.size() > topN) names.resize(topN);
    std::reverse(names.begin(), names.end()); // top variable ends up at top of hbar

    const int n = (int)names.size();
    const std::string nameA = "hA_" + modeA + "_" + modeB + "_" + bin;
    const std::string nameB = "hB_" + modeA + "_" + modeB + "_" + bin;
    TH1D hA(nameA.c_str(), "", n, 0, n);
    TH1D hB(nameB.c_str(), "", n, 0, n);

    hA.SetDirectory(nullptr);
    hB.SetDirectory(nullptr);
    for (int i = 0; i < n; ++i) {
        hA.GetXaxis()->SetBinLabel(i + 1, names[i].c_str());
        hA.SetBinContent(i + 1, get(names[i], impA));
        hB.SetBinContent(i + 1, get(names[i], impB));
    }

    TCanvas c(("imp_" + modeA + "_vs_" + modeB + "_" + bin).c_str(),
             "Importance comparison", 1100, std::max(650, 28 * n + 150));
    c.SetLeftMargin(0.30);

    hA.SetStats(false);
    hA.SetFillColorAlpha(kAzure - 4, 0.75);
    hA.SetLineColor(kAzure + 2);
    hA.SetBarWidth(0.4);
    hA.SetBarOffset(0.1);
    hB.SetFillColorAlpha(kOrange + 7, 0.75);
    hB.SetLineColor(kOrange + 10);
    hB.SetBarWidth(0.4);
    hB.SetBarOffset(0.5);

    const double ymax = 1.15 * std::max(hA.GetMaximum(), hB.GetMaximum());
    hA.SetMinimum(0.0);
    hA.SetMaximum(ymax > 0 ? ymax : 1.0);
    hA.SetTitle((bin + ": " + modeA + " vs " + modeB +
                " variable importance;;Fraction of splits").c_str());
    hA.GetXaxis()->SetLabelSize(0.03);

    hA.Draw("hbar");
    hB.Draw("hbar same");

    TLegend leg(0.55, 0.15, 0.88, 0.25);
    leg.AddEntry(&hA, modeA.c_str(), "f");
    leg.AddEntry(&hB, modeB.c_str(), "f");
    leg.Draw();

    gSystem->mkdir("tmva/plots/poster", true);
    const std::string outPath = "tmva/plots/poster/importance_" + modeA +
                                "_vs_" + modeB + "_" + bin + ".png";
    c.SaveAs(outPath.c_str());
    std::cout << "Saved " << outPath << "\n";
}

} // namespace

void poster_plots() {
    gStyle->SetOptStat(0);
    gSystem->mkdir("tmva/plots/poster", true);

    for (const auto& bin : kJetBins) {
        rocOverlay(bin.tag);
        importanceCompare("inclusive", "charge", bin.tag);
        importanceCompare("inclusive", "kinematic", bin.tag);
        importanceCompare("inclusive", "kinematics-blind", bin.tag);
    }

    std::cout << "\nPoster plots saved to tmva/plots/poster/\n";
}