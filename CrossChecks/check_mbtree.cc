{
  TFile* f = TFile::Open("../TTrees/MC/outtree_MB_merged.root", "READ");
  if (!f || f->IsZombie()) { printf("cannot open\n"); return; }
  TList* keys = f->GetListOfKeys();
  keys->Print();
  TTree* t = (TTree*)f->Get("tree");
  if (t) t->Print("toponly");
}
