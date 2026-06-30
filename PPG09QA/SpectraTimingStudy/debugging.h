//////////////////////////////////////////////////////////
// This class has been automatically generated on
// Fri Apr 24 20:20:53 2026 by ROOT version 6.32.06
// from TTree jet_tree/chi2 skim with trigger bit 22
// found on file: skim_10runs.root
//////////////////////////////////////////////////////////

#ifndef debugging_h
#define debugging_h

#include <TROOT.h>
#include <TChain.h>
#include <TFile.h>

// Header file for the classes stored in the TTree if any.

class debugging {
public :
   TTree          *fChain;   //!pointer to the analyzed TTree or TChain
   Int_t           fCurrent; //!current Tree number in a TChain

// Fixed size dimensions of array or collections stored in the TTree if any.

   // Declaration of leaf types
   Float_t         zvtx;
   Int_t           jet_n;
   Int_t           calib_jet_n;
   Float_t         alljetfrcoh[41];   //[jet_n]
   Float_t         alljetfrcem[41];   //[jet_n]
   Float_t         jet_et[41];   //[jet_n]
   Float_t         jet_pt[41];   //[jet_n]
   Float_t         jet_t[41];   //[jet_n]
   Float_t         jet_pt_calib[41];   //[calib_jet_n]
   Float_t         jet_eta[41];   //[jet_n]
   Float_t         jet_phi[41];   //[jet_n]

   // List of branches
   TBranch        *b_zvtx;   //!
   TBranch        *b_jet_n;   //!
   TBranch        *b_calib_jet_n;   //!
   TBranch        *b_alljetfrcoh;   //!
   TBranch        *b_alljetfrcem;   //!
   TBranch        *b_jet_et;   //!
   TBranch        *b_jet_pt;   //!
   TBranch        *b_jet_t;   //!
   TBranch        *b_jet_pt_calib;   //!
   TBranch        *b_jet_eta;   //!
   TBranch        *b_jet_phi;   //!

   debugging(TTree *tree=0);
   virtual ~debugging();
   virtual Int_t    Cut(Long64_t entry);
   virtual Int_t    GetEntry(Long64_t entry);
   virtual Long64_t LoadTree(Long64_t entry);
   virtual void     Init(TTree *tree);
   virtual void     Loop();
   virtual bool     Notify();
   virtual void     Show(Long64_t entry = -1);
};

#endif

#ifdef debugging_cxx
debugging::debugging(TTree *tree) : fChain(0) 
{
// if parameter tree is not specified (or zero), connect the file
// used to generate this class and read the Tree.
   if (tree == 0) {
      TFile *f = (TFile*)gROOT->GetListOfFiles()->FindObject("skim_10runs.root");
      if (!f || !f->IsOpen()) {
         f = new TFile("skim_10runs.root");
      }
      f->GetObject("jet_tree",tree);

   }
   Init(tree);
}

debugging::~debugging()
{
   if (!fChain) return;
   delete fChain->GetCurrentFile();
}

Int_t debugging::GetEntry(Long64_t entry)
{
// Read contents of entry.
   if (!fChain) return 0;
   return fChain->GetEntry(entry);
}
Long64_t debugging::LoadTree(Long64_t entry)
{
// Set the environment to read one entry
   if (!fChain) return -5;
   Long64_t centry = fChain->LoadTree(entry);
   if (centry < 0) return centry;
   if (fChain->GetTreeNumber() != fCurrent) {
      fCurrent = fChain->GetTreeNumber();
      Notify();
   }
   return centry;
}

void debugging::Init(TTree *tree)
{
   // The Init() function is called when the selector needs to initialize
   // a new tree or chain. Typically here the branch addresses and branch
   // pointers of the tree will be set.
   // It is normally not necessary to make changes to the generated
   // code, but the routine can be extended by the user if needed.
   // Init() will be called many times when running on PROOF
   // (once per file to be processed).

   // Set branch addresses and branch pointers
   if (!tree) return;
   fChain = tree;
   fCurrent = -1;
   fChain->SetMakeClass(1);

   fChain->SetBranchAddress("zvtx", &zvtx, &b_zvtx);
   fChain->SetBranchAddress("jet_n", &jet_n, &b_jet_n);
   fChain->SetBranchAddress("calib_jet_n", &calib_jet_n, &b_calib_jet_n);
   fChain->SetBranchAddress("alljetfrcoh", alljetfrcoh, &b_alljetfrcoh);
   fChain->SetBranchAddress("alljetfrcem", alljetfrcem, &b_alljetfrcem);
   fChain->SetBranchAddress("jet_et", jet_et, &b_jet_et);
   fChain->SetBranchAddress("jet_pt", jet_pt, &b_jet_pt);
   fChain->SetBranchAddress("jet_t", jet_t, &b_jet_t);
   fChain->SetBranchAddress("jet_pt_calib", jet_pt_calib, &b_jet_pt_calib);
   fChain->SetBranchAddress("jet_eta", jet_eta, &b_jet_eta);
   fChain->SetBranchAddress("jet_phi", jet_phi, &b_jet_phi);
   Notify();
}

bool debugging::Notify()
{
   // The Notify() function is called when a new file is opened. This
   // can be either for a new TTree in a TChain or when when a new TTree
   // is started when using PROOF. It is normally not necessary to make changes
   // to the generated code, but the routine can be extended by the
   // user if needed. The return value is currently not used.

   return true;
}

void debugging::Show(Long64_t entry)
{
// Print contents of entry.
// If entry is not specified, print current entry
   if (!fChain) return;
   fChain->Show(entry);
}
Int_t debugging::Cut(Long64_t entry)
{
// This function may be called from Loop.
// returns  1 if entry is accepted.
// returns -1 otherwise.
   return 1;
}
#endif // #ifdef debugging_cxx
