// Purity files with chosen SOURCES REPLACED by those of a source file, totals rebuilt (2026-11-19; generalizes
// makePurityJESPlaceholder_PF.C, which swaps only JEU / JER). For each source in `srcs` the histograms
// h_sysRel_<src><sx> and, if the source file has them, the signed h_varRel_<src>_<k><sx> (k = 0, 1, ...) are taken from the
// source file at each target bin centre; everything else is copied. h_sysRel_total = quadrature of the eight sources,
// h_sysRel_uncorr = quadrature of fitRangeHigh, tplStat, JEU, JER, fakeMuJet, fitBias (a source missing from the target is added) (bGS and cMult are the correlated ones),
// h_sysAbs_total and the error of h_bPurity_sysAbs = total x purity. Central values untouched.
// Usage, from src/systematics/ (the source file holds pp names without a suffix and PbPb names with _C<i>):
//   root -l -b -q 'replacePuritySources_PF.C("_csvV2_2D7bins", "_csvV2_2D7binsCMsm", "purityCMult_smooth_PF_7bins_toys50.root", "cMult")'
#include "TFile.h"
#include "TH1.h"
#include "TKey.h"
#include "TNamed.h"
#include <map>
#include <vector>
#include "TObjString.h"
#include "TObjArray.h"
#include <cmath>

namespace rps {
const char *srcKey[8] = {"bGS", "cMult", "fitRangeHigh", "tplStat", "JEU", "JER", "fakeMuJet", "fitBias"};   // fitBias: closure bias of the TVirtualFitter chi2 (2026-11-30), uncorrelated
bool replace(TFile *fin, TFile *fsrc, TFile *fout, TString sx, const std::vector<TString> &srcs){
  fout->cd();
  TIter it(fin->GetListOfKeys()); TKey *k;
  std::map<TString, TH1*> h;
  while((k = (TKey*) it())){
    TString n = k->GetName();
    if(sx == "" ? n.Contains("_C") : !n.EndsWith(sx)) continue;
    TObject *o = k->ReadObj();
    if(o->InheritsFrom("TH1")){ TH1 *c = (TH1*) o->Clone(n); c->SetDirectory(fout); h[n] = c; }
  }
  auto copyFrom = [&](const TString &n, bool required){
    TH1 *s = (TH1*) fsrc->Get(n), *t = h.count(n) ? h[n] : nullptr;
    if(!s || !t){ if(required) printf("ERROR: %s missing (source %d, target %d)\n", n.Data(), s != nullptr, t != nullptr); return !required; }
    for(int i = 1; i <= t->GetNbinsX(); i++){ const double x = t->GetBinCenter(i); t->SetBinContent(i, s->GetBinContent(s->FindBin(x))); t->SetBinError(i, 0.); }
    return true; };
  for(const TString &src : srcs){
    // a source the target file does not have yet (fitBias, 2026-11-30): booked as a clone of the total, filled below
    { const TString n = Form("h_sysRel_%s%s", src.Data(), sx.Data()); TH1 *T0 = h.count("h_sysRel_total" + sx) ? h["h_sysRel_total" + sx] : nullptr;
      if(!h.count(n) && T0){ TH1 *c = (TH1*) T0->Clone(n); c->Reset(); c->SetTitle(src); c->SetDirectory(fout); h[n] = c; } }
    if(!copyFrom(Form("h_sysRel_%s%s", src.Data(), sx.Data()), true)) return false;
    for(int q = 0; q < 8; q++){ const TString n = Form("h_varRel_%s_%d%s", src.Data(), q, sx.Data()); if(h.count(n) && !copyFrom(n, true)) return false; }
  }
  TH1 *T = h["h_sysRel_total" + sx], *U = h["h_sysRel_uncorr" + sx], *P = h["h_bPurity_nominal" + sx], *A = h["h_sysAbs_total" + sx], *B = h["h_bPurity_sysAbs" + sx];
  if(!T || !U || !P || !A || !B){ printf("ERROR: total histograms missing for '%s'\n", sx.Data()); return false; }
  for(int i = 1; i <= T->GetNbinsX(); i++){
    double s2 = 0., u2 = 0.;
    for(int q = 0; q < 8; q++){ TH1 *v = h.count(Form("h_sysRel_%s%s", srcKey[q], sx.Data())) ? h[Form("h_sysRel_%s%s", srcKey[q], sx.Data())] : nullptr; const double x = v ? v->GetBinContent(i) : 0.; s2 += x*x; if(q >= 2) u2 += x*x; }
    T->SetBinContent(i, sqrt(s2)); U->SetBinContent(i, sqrt(u2));
    A->SetBinContent(i, sqrt(s2)*P->GetBinContent(i)); B->SetBinError(i, sqrt(s2)*P->GetBinContent(i));
  }
  for(auto &kv : h) kv.second->Write();
  return true;
}
}

void replacePuritySources_PF(TString inTag, TString outTag, TString srcFile, TString srcList){
  const TString d = "../../rootFiles/systematics/";
  std::vector<TString> srcs; { TObjArray *a = srcList.Tokenize(","); for(int i = 0; i < a->GetEntries(); i++) srcs.push_back(((TObjString*) a->At(i))->String()); }
  TFile *ip = TFile::Open(d + "bPuritySys_total_PFJets_pp" + inTag + ".root"), *ia = TFile::Open(d + "bPuritySys_PFJets_PbPb" + inTag + ".root"), *sf = TFile::Open(d + srcFile);
  if(!ip || !ia || !sf){ printf("ERROR: inputs\n"); return; }
  const TString txt = Form("sources %s replaced by those of %s (replacePuritySources_PF.C, 2026-11-19); totals rebuilt.", srcList.Data(), srcFile.Data());
  TFile *op = TFile::Open(d + "bPuritySys_total_PFJets_pp" + outTag + ".root", "RECREATE");
  if(!rps::replace(ip, sf, op, "", srcs)) return;
  TNamed *ii = (TNamed*) ip->Get("info"); TNamed info("info", Form("%s with %s Previous info: %s", ip->GetName(), txt.Data(), ii ? ii->GetTitle() : "")); op->cd(); info.Write(); op->Close();
  TFile *oa = TFile::Open(d + "bPuritySys_PFJets_PbPb" + outTag + ".root", "RECREATE");
  for(const char *c : {"_C4", "_C3", "_C2", "_C1"}) if(!rps::replace(ia, sf, oa, c, srcs)) return;
  TNamed *ia2 = (TNamed*) ia->Get("info"); TNamed infoA("info", Form("%s with %s Previous info: %s", ia->GetName(), txt.Data(), ia2 ? ia2->GetTitle() : "")); oa->cd(); infoA.Write(); oa->Close();
  printf("wrote %sbPuritySys_{total_PFJets_pp,PFJets_PbPb}%s.root\n", d.Data(), outTag.Data());
}
