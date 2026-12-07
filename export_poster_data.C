// tmva/export_poster_data.C — exports AUC and working-point (background
// rejection at fixed signal efficiency) summary data from the twelve
// final trained models (tmva/BDT_<mode>_<bin>.root, from
// train_bdt_jetbins.C) to plain CSV. This macro exists so the poster
// plotting scripts (scripts/poster_final_summary.py,
// scripts/poster_working_point.py) can run as pure Python/pandas/
// matplotlib, without PyROOT -- which is not installed in this
// project's .venv (only the `root` CLI / C++ macros are). All ROOT-file
// reading happens here, once, in C++.
//
// Usage (from the project root):
//   root -l -b -q 'tmva/export_poster_data.C()'
//
// Output:
//   tmva/plots/poster/final_auc_summary.csv      mode,bin,aucTest,aucTrain,gap
//   tmva/plots/poster/working_point_summary.csv  mode,bin,effS_target,rejB

#include "../macros/bdtCommon.h"

#include "TDirectory.h"
#include "TFile.h"
#include "TH1.h"
#include "TParameter.h"
#include "TSystem.h"

#include <cmath>
#include <fstream>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

namespace {

const double kNaN = std::numeric_limits<double>::quiet_NaN();

void writeCsvValue(std::ofstream& out, double v) {
    if (std::isnan(v)) out << "nan";
    else out << v;
}

} // namespace

void export_poster_data(const char* outDir = "tmva/plots/poster",
                        std::vector<double> targetEffs = {0.3, 0.5, 0.7}) {
    gSystem->mkdir(outDir, true);

    const std::string aucPath = std::string(outDir) + "/final_auc_summary.csv";
    const std::string wpPath  = std::string(outDir) + "/working_point_summary.csv";
    std::ofstream aucOut(aucPath);
    std::ofstream wpOut(wpPath);
    aucOut << "mode,bin,aucTest,aucTrain,gap\n";
    wpOut  << "mode,bin,effS_target,rejB\n";

    for (const char* mode : kModes) {
        for (const auto& bin : kJetBins) {
            const std::string model = std::string("BDT_") + mode + "_" + bin.tag;
            const std::string path = "tmva/" + model + ".root";

            TFile f(path.c_str(), "READ");
            if (f.IsZombie()) {
                std::cerr << "WARNING: missing " << path << "; writing NaN rows.\n";
                aucOut << mode << "," << bin.tag << ","; writeCsvValue(aucOut, kNaN);
                aucOut << ","; writeCsvValue(aucOut, kNaN);
                aucOut << ","; writeCsvValue(aucOut, kNaN); aucOut << "\n";
                for (double e : targetEffs) {
                    wpOut << mode << "," << bin.tag << "," << e << ",";
                    writeCsvValue(wpOut, kNaN); wpOut << "\n";
                }
                continue;
            }

            TParameter<Double_t>* testPar = nullptr;
            TParameter<Double_t>* trainPar = nullptr;
            f.GetObject("AUC_test", testPar);
            f.GetObject("AUC_train", trainPar);
            const double aucTest  = testPar  ? testPar->GetVal()  : kNaN;
            const double aucTrain = trainPar ? trainPar->GetVal() : kNaN;
            const double gap = (!std::isnan(aucTest) && !std::isnan(aucTrain))
                              ? aucTrain - aucTest : kNaN;

            aucOut << mode << "," << bin.tag << ","; writeCsvValue(aucOut, aucTest);
            aucOut << ","; writeCsvValue(aucOut, aucTrain);
            aucOut << ","; writeCsvValue(aucOut, gap); aucOut << "\n";

            const std::string dataset = "data/dataset_" + model + "/Method_BDT/BDT";
            TDirectory* dir = f.GetDirectory(dataset.c_str());
            TH1* roc = nullptr;
            if (dir) dir->GetObject("MVA_BDT_rejBvsS", roc);
            if (!roc) {
                std::cerr << "WARNING: no MVA_BDT_rejBvsS in " << path
                          << "; writing NaN working-point rows.\n";
                for (double e : targetEffs) {
                    wpOut << mode << "," << bin.tag << "," << e << ",";
                    writeCsvValue(wpOut, kNaN); wpOut << "\n";
                }
                continue;
            }

            const double xlo = roc->GetXaxis()->GetXmin();
            const double xhi = roc->GetXaxis()->GetXmax();
            for (double e : targetEffs) {
                double rejB = kNaN;
                if (e < xlo || e > xhi) {
                    std::cerr << "WARNING: " << model << " effS=" << e
                              << " outside histogram range [" << xlo << "," << xhi
                              << "]; writing NaN.\n";
                } else {
                    rejB = roc->Interpolate(e);
                }
                wpOut << mode << "," << bin.tag << "," << e << ",";
                writeCsvValue(wpOut, rejB); wpOut << "\n";
            }
        }
    }

    aucOut.close();
    wpOut.close();
    std::cout << "Saved " << aucPath << "\n";
    std::cout << "Saved " << wpPath << "\n";
}