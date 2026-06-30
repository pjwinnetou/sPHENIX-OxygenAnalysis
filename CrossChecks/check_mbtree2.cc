{
  TFile* f = TFile::Open("../TTrees/MC/outtree_MB_merged.root", "READ");
  if (!f || f->IsZombie()) { printf("cannot open\n"); return; }
  TTree* t = (TTree*)f->Get("towerntup");
  if (!t) { printf("no towerntup\n"); return; }
  t->Print("toponly");
}
