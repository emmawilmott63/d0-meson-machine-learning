#include <TFile.h>
#include <TTree.h>
#include <TSystem.h>
#include <iostream>

void countTree(TFile* f, const char* path) {
    TTree* t = (TTree*)f->Get(path);
    if (!t) { std::cout << "  " << path << ": NOT FOUND\n"; return; }

    Int_t classID; Float_t weight;
    t->SetBranchAddress("classID", &classID);
    t->SetBranchAddress("weight", &weight);

    Long64_t nSig = 0, nBkg = 0;
    Double_t wSig = 0, wBkg = 0;
    Long64_t n = t->GetEntries();
    for (Long64_t i = 0; i < n; ++i) {
        t->GetEntry(i);
        if (classID == 0) { nSig++; wSig += weight; }
        else               { nBkg++; wBkg += weight; }
    }
    std::cout << "  " << path
               << ": Signal = " << nSig << " (sumW=" << wSig << ")"
               << "   Background = " << nBkg << " (sumW=" << wBkg << ")\n";
}

void signal_summary(const char* dir = "tmva") {
    void* dirp = gSystem->OpenDirectory(dir);
    const char* entry;
    while ((entry = gSystem->GetDirEntry(dirp))) {
        TString name(entry);
        if (!name.BeginsWith("BDT_") || !name.EndsWith(".root")) continue;
        TString path = TString(dir) + "/" + name;
        TFile* f = TFile::Open(path);
        if (!f || f->IsZombie()) { std::cout << "Cannot open " << path << "\n"; continue; }

        // dataset directory name == model name == file name without ".root"
        TString model = name; model.ReplaceAll(".root", "");
        TString base = "data/dataset_" + model + "/";

        std::cout << name << ":\n";
        countTree(f, base + "TrainTree");
        countTree(f, base + "TestTree");

        f->Close();
    }
    gSystem->FreeDirectory(dirp);
}