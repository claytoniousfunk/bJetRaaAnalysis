// Copy a systematics file without some sources (2026-10-20, user): every object
// is copied except h_sysRel_<src>_<quantity> for the listed sources, and each
// h_sysRel_total_<quantity> is rebuilt as sqrt(total^2 - sum of the dropped^2).
// Valid because every total in the inclusive / b-jet systematics files is the
// quadrature sum of the per-source histograms of that quantity (as written,
// after any flattening); the macro checks that the result is not negative.
//
// asNorm = true (2026-10-20, user: N_Z stat. and muon efficiency as a normalization
// box, not in the systematic band): the dropped sources are kept, renamed
// h_normRel_<src>_<quantity>, with h_normRel_total_<quantity> = their quadrature sum.
//
// Usage, from tools/:
//   root -l -b -q 'dropSysSources.C("<in>.root", "<out>.root", "recoFloor,belowFloorWeight,incl_recoFloor")'
//   root -l -b -q 'dropSysSources.C("<in>.root", "<out>.root", "NZstat,muonEff,zBkg,massWindow", true)'   // the N_Z normalization box (all four since 2026-10-21)
#include "TFile.h"
#include "TH1.h"
#include "TKey.h"
#include "TNamed.h"
#include "TObjString.h"
#include "TSystem.h"
#include <vector>
#include <map>
#include <cmath>

void dropSysSources(const char *in, const char *out, TString drop, bool asNorm = false){
  TFile *fi = TFile::Open(in);
  if(!fi || fi->IsZombie()){ printf("ERROR: %s did not open\n", in); return; }
  std::vector<TString> src;
  TObjArray *tok = drop.Tokenize(",");
  for(int i = 0; i < tok->GetEntries(); i++) src.push_back(((TObjString*) tok->At(i))->String());
  delete tok;
  // dropped histograms per quantity
  std::map<TString, std::vector<TH1*>> dropped;
  std::vector<TObject*> keep;
  TIter it(fi->GetListOfKeys()); TKey *k;
  while((k = (TKey*) it())){
    TString n = k->GetName(); TObject *o = k->ReadObj();
    // the KEY name is the histogram's name in this file; an earlier asNorm pass wrote
    // h_normRel_* keys around objects still named h_sysRel_*, and writing by the object
    // name turned them back into band sources (fixed 2026-10-21)
    if(TNamed *nm = dynamic_cast<TNamed*>(o)) nm->SetName(n);
    bool isDropped = false;
    for(auto &s : src){
      TString pre = "h_sysRel_" + s + "_";
      if(n.BeginsWith(pre)){ dropped[n(pre.Length(), n.Length())].push_back((TH1*) o); isDropped = true; break; }
    }
    if(!isDropped) keep.push_back(o);
  }
  int nTot = 0, nDrop = 0; double worstNeg = 0.;
  for(auto o : keep){
    TString n = o->GetName();
    if(!n.BeginsWith("h_sysRel_total_")) continue;
    auto d = dropped.find(n(15, n.Length()));
    if(d == dropped.end()) continue;
    TH1 *t = (TH1*) o; nTot++;
    for(int i = 0; i <= t->GetNbinsX() + 1; i++){
      double t2 = pow(t->GetBinContent(i), 2);
      for(auto h : d->second) t2 -= pow(h->GetBinContent(i), 2);
      if(t2 < 0.){ worstNeg = std::min(worstNeg, t2); t2 = 0.; }
      t->SetBinContent(i, sqrt(t2));
    }
    nDrop += d->second.size();
  }
  if(worstNeg < -1e-12) printf("WARNING: a total went negative by %.2g before clipping -- that total is not a plain quadrature sum\n", worstNeg);
  TFile *fo = TFile::Open(out, "RECREATE");
  for(auto o : keep) o->Write(o->GetName());
  if(asNorm) for(auto &d : dropped){
    TH1 *tot = nullptr;
    for(auto h : d.second){
      TString n = h->GetName(); n.Replace(0, 9, "h_normRel_"); h->SetName(n); h->Write(n);
      if(!tot){ tot = (TH1*) h->Clone("h_normRel_total_" + d.first); tot->SetDirectory(nullptr); tot->Reset(); tot->SetTitle("normalization (quadrature);#it{p}_{T}^{jet} [GeV];relative uncertainty"); }
      for(int i = 0; i <= tot->GetNbinsX() + 1; i++) tot->SetBinContent(i, hypot(tot->GetBinContent(i), h->GetBinContent(i)));
    }
    tot->Write();
  }
  TNamed("droppedSources", Form("%s, from %s (tools/dropSysSources.C)%s", drop.Data(), gSystem->BaseName(in), asNorm ? "; kept as h_normRel_* (normalization)" : "")).Write();
  fo->Close();
  printf("%s: dropped %d histograms (%s), rebuilt %d totals\n", out, nDrop, drop.Data(), nTot);
}
