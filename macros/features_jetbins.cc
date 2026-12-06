#include "analysisUtils.h"
#include "bdtCommon.h"

#include "TFile.h"
#include "TTree.h"
#include "TH1F.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TStyle.h"
#include "TSystem.h"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <string>
#include <vector>

// Compare signal and background for same-jet K-pi candidates, in each of
// the three shared-jet-pT bins AND each of the three BDT preselection
// modes (inclusive/charge/kinematic). Cuts come from macros/bdtCommon.h
// (passesBdtCut), the same function train_bdt_jetbins.C and
// study_bdt_params.C use -- so the panels drawn here are exactly the
// inputs each corresponding BDT model actually trains on. One pass over
// the tree fills all mode x bin combinations.

namespace {

struct Feature {
    const char* name;
    const char* label;
    int nBins;
    double lo, hi;
};

// Human-readable bin label for console output, derived from JetBin so
// the bin edges only ever live in one place (bdtCommon.h).
std::string jetBinLabel(const JetBin& b) {
    if (b.high > 1.0e8) return std::to_string((int)b.low) + "+ GeV/c";
    return std::to_string((int)b.low) + "-" + std::to_string((int)b.high) + " GeV/c";
}

}  // namespace

int main(int argc, char* argv[]) {

    const std::string inputName =
        getInputFile(argc, argv, "data/candidates_inc_5_100.root");
    const std::string tag = getTag(argc, argv, inputName);

    gSystem->mkdir("plots", true);

    const std::vector<Feature> features = {
        {"sameSign",     "Same-sign K#pi pair (0 = OS, 1 = SS)", 2, 0.0, 2.0},
        {"pxK",          "K p_{x} [GeV/c]", 50, -10.0, 10.0},
        {"pyK",          "K p_{y} [GeV/c]", 50, -10.0, 10.0},
        {"pzK",          "K p_{z} [GeV/c]", 50, -10.0, 10.0},
        {"pxPi",         "#pi p_{x} [GeV/c]", 50, -10.0, 10.0},
        {"pyPi",         "#pi p_{y} [GeV/c]", 50, -10.0, 10.0},
        {"pzPi",         "#pi p_{z} [GeV/c]", 50, -10.0, 10.0},
        {"ptK",          "K p_{T} [GeV/c]", 50, 0.0, 10.0},
        {"ptPi",         "#pi p_{T} [GeV/c]", 50, 0.0, 10.0},
        {"etaK",         "K #eta", 40, -1.1, 1.1},
        {"etaPi",        "#pi #eta", 40, -1.1, 1.1},
        {"dEta",         "#Delta#eta (K - #pi)", 50, -2.2, 2.2},
        {"dPhi",         "#Delta#phi (K - #pi)", 50, -3.2, 3.2},
        {"dR",           "#DeltaR (K, #pi)", 50, 0.0, 4.0},
        {"openAngle",    "Opening angle [rad]", 50, 0.0, 3.2},
        {"ptBalance",    "|pT_{K} - pT_{#pi}| / (pT_{K} + pT_{#pi})", 50, 0.0, 1.0},
        {"ptHard",       "Harder daughter p_{T} [GeV/c]", 50, 0.0, 10.0},
        {"ptSoft",       "Softer daughter p_{T} [GeV/c]", 50, 0.0, 6.0},
        {"ptSum",        "Scalar p_{T} sum (K + #pi) [GeV/c]", 50, 0.0, 15.0},
        {"pairPt",       "Pair p_{T} [GeV/c]", 50, 0.0, 15.0},
        {"pairEta",      "Pair #eta", 40, -1.1, 1.1},
        {"cosThetaStar", "cos#theta* (K, pair rest frame)", 40, -1.0, 1.0},

        // sameJet is deliberately omitted: after the same-jet selection it
        // is always 1 and therefore carries no separation information.
        {"jetPt",        "Shared-jet p_{T} [GeV/c]", 50, 0.0, 40.0},
        {"zJet",         "Pair p_{T} / jet p_{T}", 50, 0.0, 1.5},
        {"dRJet",        "#DeltaR (pair, shared jet axis)", 50, 0.0, 5.0},
        {"jetMass",      "Shared-jet mass [GeV/c^{2}]", 50, 0.0, 8.0},
        {"jetEta",       "Shared-jet #eta", 40, -2.0, 2.0},

        {"isoRel02",     "Charged isolation, R = 0.2", 50, 0.0, 5.0},
        {"isoRel03",     "Charged isolation, R = 0.3", 50, 0.0, 5.0},
        {"isoRel",       "Charged isolation, R = 0.4", 50, 0.0, 5.0},
        {"isoRel06",     "Charged isolation, R = 0.6", 50, 0.0, 5.0},
        {"isoNeutralRel","Neutral isolation, R = 0.4", 50, 0.0, 5.0},

        {"nCharged",     "Charged multiplicity (|#eta|<1)", 50, 0.0, 50.0},
        {"nJets",        "Number of jets (|#eta|<1)", 8, 0.0, 8.0},
        {"sphericityT",  "Transverse sphericity", 40, 0.0, 1.0},
        {"thrustT",      "Transverse thrust", 40, 0.6, 1.0},
        {"mass",         "M_{K#pi} [GeV/c^{2}] (not a training variable)", 50, 1.6, 2.1}
    };

    const int nFeatures = (int)features.size();
    const int nModes   = (int)(sizeof(kModes)   / sizeof(kModes[0]));
    const int nJetBins = (int)(sizeof(kJetBins) / sizeof(kJetBins[0]));

    TFile input(inputName.c_str(), "READ");
    if (input.IsZombie()) {
        std::cerr << "Could not open " << inputName << "\n";
        return 1;
    }

    TTree* tree = nullptr;
    input.GetObject("Candidates", tree);
    if (!tree) {
        std::cerr << "Could not find TTree 'Candidates' in " << inputName << "\n";
        return 1;
    }

    int isSignal = 0;
    float weight = 1.0f;
    float sameJetFlag = 0.0f;
    tree->SetBranchAddress("isSignal", &isSignal);
    tree->SetBranchAddress("weight", &weight);
    if (tree->SetBranchAddress("sameJet", &sameJetFlag) < 0) {
        std::cerr << "Required jet branches missing. Regenerate candidates with buildtree_jetbins.\n";
        return 1;
    }

    bool sameSign = false;
    const int sameSignIndex = 0; // index of "sameSign" in features, checked below
    if (tree->SetBranchAddress("sameSign", &sameSign) < 0) {
        std::cerr << "Branch 'sameSign' not found. Regenerate the candidate file.\n";
        return 1;
    }
    if (std::string(features[sameSignIndex].name) != "sameSign") {
        std::cerr << "Internal error: sameSignIndex no longer points at 'sameSign'.\n";
        return 1;
    }

    std::vector<float> values(features.size(), 0.0f);
    for (int k = 0; k < nFeatures; ++k) {
        if (features[k].name == std::string("sameSign")) continue;
        if (tree->SetBranchAddress(features[k].name, &values[k]) < 0) {
            std::cerr << "Branch '" << features[k].name << "' not found. "
                      << "Regenerate candidates with the updated buildtree.\n";
            return 1;
        }
    }

    // jetPt and ptK drive the mode/bin cuts (macros/bdtCommon.h) and are
    // already read into `values` above; do not bind them a second time,
    // or SetBranchAddress would silently move the scalar elsewhere.
    int jetPtIndex = -1, ptKIndex = -1;
    for (int k = 0; k < nFeatures; ++k) {
        if (features[k].name == std::string("jetPt")) jetPtIndex = k;
        if (features[k].name == std::string("ptK"))   ptKIndex = k;
    }
    if (jetPtIndex < 0 || ptKIndex < 0) {
        std::cerr << "Internal error: jetPt/ptK missing from the feature list.\n";
        return 1;
    }

    // histograms[mode][bin][feature]
    std::vector<std::vector<std::vector<TH1F*> > >
        hSig(nModes, std::vector<std::vector<TH1F*> >(nJetBins)),
        hBkg(nModes, std::vector<std::vector<TH1F*> >(nJetBins));

    for (int im = 0; im < nModes; ++im) {
        for (int ib = 0; ib < nJetBins; ++ib) {
            const std::string suffix =
                std::string("_") + kModes[im] + "_" + kJetBins[ib].tag;
            for (const auto& f : features) {
                TH1F* s = new TH1F((std::string("sig_") + f.name + suffix).c_str(),
                    (std::string(";") + f.label + ";Fraction of candidates").c_str(),
                    f.nBins, f.lo, f.hi);
                TH1F* b = new TH1F((std::string("bkg_") + f.name + suffix).c_str(),
                    (std::string(";") + f.label + ";Fraction of candidates").c_str(),
                    f.nBins, f.lo, f.hi);
                s->SetDirectory(nullptr);
                b->SetDirectory(nullptr);
                s->Sumw2();
                b->Sumw2();
                hSig[im][ib].push_back(s);
                hBkg[im][ib].push_back(b);
            }
        }
    }

    std::vector<std::vector<long long> > nSig(nModes, std::vector<long long>(nJetBins, 0));
    std::vector<std::vector<long long> > nBkg(nModes, std::vector<long long>(nJetBins, 0));
    const Long64_t nEntries = tree->GetEntries();

    for (Long64_t i = 0; i < nEntries; ++i) {
        tree->GetEntry(i);
        if (sameJetFlag < 0.5f) continue; // enforce same-jet selection defensively

        int ib = -1;
        for (int b = 0; b < nJetBins; ++b) {
            if (values[jetPtIndex] >= kJetBins[b].low &&
                values[jetPtIndex] < kJetBins[b].high) {
                ib = b;
                break;
            }
        }
        if (ib < 0) continue;

        values[sameSignIndex] = sameSign ? 1.0f : 0.0f;

        for (int im = 0; im < nModes; ++im) {
            if (!passesBdtCut(kModes[im], kJetBins[ib], values[jetPtIndex],
                               sameSign, values[ptKIndex])) {
                continue;
            }
            if (isSignal == 1) ++nSig[im][ib];
            else ++nBkg[im][ib];

            for (int k = 0; k < nFeatures; ++k) {
                if (isSignal == 1) hSig[im][ib][k]->Fill(values[k]);
                else hBkg[im][ib][k]->Fill(values[k], weight);
            }
        }
    }
    input.Close();

    gStyle->SetOptStat(0);
    const int nCols = 6;

    for (int im = 0; im < nModes; ++im) {
        const std::string mode = kModes[im];

        // sameSign is excluded from the plotted/scored panels only in
        // "charge" mode, matching includeSameSignFeature() in
        // macros/bdtCommon.h: after the opposite-sign cut it is constant
        // (always 0) and carries zero separation information. It is
        // still filled above (harmless) but simply not drawn or scored
        // here, so each mode's panels match that mode's actual BDT
        // feature set exactly.
        std::vector<int> activeFeatures;
        for (int k = 0; k < nFeatures; ++k) {
            if (!includeSameSignFeature(mode) &&
                features[k].name == std::string("sameSign")) continue;
            activeFeatures.push_back(k);
        }
        const int nActive = (int)activeFeatures.size();
        const int nPads = nActive + 1; // + legend
        const int nRows = (nPads + nCols - 1) / nCols;

        const std::string plotDir = "plots/" + mode;
        gSystem->mkdir(plotDir.c_str(), true);

        for (int ib = 0; ib < nJetBins; ++ib) {
            const JetBin& bin = kJetBins[ib];
            std::cout << "\n===== mode=" << mode << "  shared-jet pT "
                      << jetBinLabel(bin) << " =====\n"
                      << "Signal rows: " << nSig[im][ib] << "\n"
                      << "Background rows: " << nBkg[im][ib] << "\n"
                      << "Separation (0 = identical shapes, 1 = no overlap):\n";

            struct Score { std::string name; double sep; };
            std::vector<Score> scores;
            for (int k : activeFeatures) {
                TH1F* s = hSig[im][ib][k];
                TH1F* b = hBkg[im][ib][k];
                const double iS = s->Integral(0, s->GetNbinsX() + 1);
                const double iB = b->Integral(0, b->GetNbinsX() + 1);
                if (iS > 0) s->Scale(1.0 / iS);
                if (iB > 0) b->Scale(1.0 / iB);

                double sep = 0.0;
                for (int bb = 0; bb <= s->GetNbinsX() + 1; ++bb)
                    sep += std::abs(s->GetBinContent(bb) - b->GetBinContent(bb));
                sep *= 0.5;
                scores.push_back({features[k].name, sep});
            }
            std::sort(scores.begin(), scores.end(),
                      [](const Score& a, const Score& b) { return a.sep > b.sep; });
            for (const auto& score : scores)
                std::cout << "  " << score.name << ": " << score.sep << "\n";

            TCanvas canvas((std::string("canvas_") + mode + "_" + bin.tag).c_str(),
                           (std::string("Features, ") + mode + ", shared-jet pT "
                            + jetBinLabel(bin)).c_str(),
                           400 * nCols, 330 * nRows);
            canvas.Divide(nCols, nRows);

            int pad = 1;
            for (int k : activeFeatures) {
                canvas.cd(pad++);
                TH1F* s = hSig[im][ib][k];
                TH1F* b = hBkg[im][ib][k];
                s->SetLineColor(kBlue + 1);
                s->SetLineWidth(2);
                b->SetLineColor(kRed + 1);
                b->SetLineWidth(2);
                s->SetMaximum(1.3 * std::max(s->GetMaximum(), b->GetMaximum()));
                s->SetMinimum(0);
                s->Draw("HIST");
                b->Draw("HIST SAME");
            }

            canvas.cd(pad);
            TLegend leg(0.08, 0.35, 0.92, 0.65);
            leg.AddEntry(hSig[im][ib][activeFeatures[0]], "Signal: truth D^{0}#rightarrowK#pi", "l");
            leg.AddEntry(hBkg[im][ib][activeFeatures[0]], "Background: other same-jet K#pi pairs", "l");
            leg.Draw();

            const std::string outName =
                plotDir + "/features" + tag + "_" + bin.tag + ".png";
            canvas.SaveAs(outName.c_str());
            std::cout << "Saved " << outName << "\n";
        }
    }

    for (int im = 0; im < nModes; ++im)
        for (int ib = 0; ib < nJetBins; ++ib) {
            for (TH1F* h : hSig[im][ib]) delete h;
            for (TH1F* h : hBkg[im][ib]) delete h;
        }
    return 0;
}