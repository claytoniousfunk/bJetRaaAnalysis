// Copy a results (systematics) file with every systematic source SMOOTHED OVER JET pT (2026-11-19, user: "apply this
// smoothing to all the other sources of systematic uncertainty"), the recipe of the b-purity sources
// (src/plots/bPurity/refitPurityCMult_PF.C, smoothPurityJESJER_PF.C):
//   for every h_sysRel_<src>_<quantity> (not the total, not the sources listed in `skip`, by default the b-purity ones,
//   which are smoothed where they are measured), the relative uncertainty s(pT) = a + b ln(pT / 100 GeV) is fitted over
//   the reported range, weights 1 / sigma^2 with sigma = h_statRel_<quantity> (the quantity's own relative stat. error),
//   and replaced by the monotonic ENVELOPE E = max(|fit|, chord), the chord of |fit| straight in ln pT between the first
//   and the last reported bin centre, held at its end values outside (a line that does not cross zero is unchanged);
//   bins outside the reported range take the fit at the nearest edge.
//   Reported range: 80-bHi GeV (4th arg, 300 since 2026-12-04, 200 before) on the b-jet axes (b-jet file, inclusive "_bjet"), 80-400 GeV on the inclusive "_incl" axis.
//   h_sysRel_total_<quantity> is rebuilt as the quadrature sum of the sources (smoothed and skipped ones as written).
//   Normalization (h_normRel_*), stat. and central values are copied unchanged.
// The fit is linear in ln pT: a source with a strong non-monotonic shape (e.g. the central inclusive JES, which falls
// from 20% at 80 GeV to 4% at 130 and rises again) is described only on average; compare raw and smoothed with
// src/systematics/plotSmoothFitForms_PF.C.
// form (5th arg, 2026-12-07, VARIANT, not nominal): "ln" (default) = a + b ln(pT/100) as above; "inv" = a + b (100 GeV / pT),
// which levels off at high pT instead of continuing to fall (same weights and envelope, the chord straight in 100/pT).
// Compare the two with src/systematics/plotSmoothFitForms_PF.C.
// Usage, from tools/:
//   root -l -b -q 'smoothSysSources.C("<in>.root", "<out>.root")'          // skip = "bPurity" (prefix match)
#include "TFile.h"
#include "TH1.h"
#include "TKey.h"
#include "TNamed.h"
#include "TObjString.h"
#include "TSystem.h"
#include "TMath.h"
#include <vector>
#include <map>
#include <set>
#include <cmath>

namespace sss {
struct Fit { double a = 0., b = 0.; bool ok = false; };
bool invForm = false;
double L(double x){ return invForm ? 100./x : log(x/100.); }
Fit fit(TH1 *y, TH1 *e, double lo, double hi){
  Fit f; double S = 0, Sx = 0, Sxx = 0, Sy = 0, Sxy = 0; int n = 0;
  for(int i = 1; i <= y->GetNbinsX(); i++){
    const double xl = y->GetXaxis()->GetBinLowEdge(i); if(xl < lo - 1e-6 || xl >= hi - 1e-6) continue;
    const double s = e ? e->GetBinContent(e->FindBin(y->GetBinCenter(i))) : 0.; if(!(s > 0.)) continue;
    const double w = 1./(s*s), x = L(y->GetBinCenter(i)), v = y->GetBinContent(i);
    S += w; Sx += w*x; Sxx += w*x*x; Sy += w*v; Sxy += w*x*v; n++;
  }
  const double D = S*Sxx - Sx*Sx;
  if(n >= 2 && D > 0.){ f.a = (Sxx*Sy - Sx*Sxy)/D; f.b = (S*Sxy - Sx*Sy)/D; f.ok = true; }
  else if(n == 1){ f.a = Sy/S; f.ok = true; }
  return f;
}
}

// bHi (2026-12-04): upper edge of the reported range on the b-jet axes, 300 for the 80-300 GeV nominal, 200 for files reported at 80-200
void smoothSysSources(const char *in, const char *out, TString skip = "bPurity", double bHi = 300., TString form = "ln"){
  using namespace sss;
  if(form != "ln" && form != "inv"){ printf("ERROR: form must be ln or inv\n"); return; }
  invForm = (form == "inv");
  TFile *fi = TFile::Open(in);
  if(!fi || fi->IsZombie()){ printf("ERROR: %s did not open\n", in); return; }
  std::vector<TString> skips; { TObjArray *t = skip.Tokenize(","); for(int i = 0; i < t->GetEntries(); i++) skips.push_back(((TObjString*) t->At(i))->String()); delete t; }
  std::vector<TObject*> objs; std::set<TString> quants;
  TIter it(fi->GetListOfKeys()); TKey *k;
  while((k = (TKey*) it())){
    TString n = k->GetName(); TObject *o = k->ReadObj();
    if(TNamed *nm = dynamic_cast<TNamed*>(o)) nm->SetName(n);
    objs.push_back(o);
    if(n.BeginsWith("h_statRel_")) quants.insert(n(10, n.Length()));
  }
  std::map<TString, TH1*> byName; for(auto o : objs) byName[o->GetName()] = dynamic_cast<TH1*>(o);
  // source histograms per quantity: h_sysRel_<src>_<q>, q = the longest quantity that ends the name
  std::map<TString, std::vector<TH1*>> perQ;
  int nSm = 0, nSkip = 0; double worst = 0.; TString worstN;
  for(auto o : objs){
    TString n = o->GetName(); if(!n.BeginsWith("h_sysRel_") || n.BeginsWith("h_sysRel_total_")) continue;
    TString q = ""; for(auto &c : quants) if(n.EndsWith("_" + c) && c.Length() > q.Length()) q = c;
    if(q == ""){ printf("WARNING: no quantity for %s, left as is\n", n.Data()); continue; }
    TH1 *h = (TH1*) o; perQ[q].push_back(h);
    const TString src = n(9, n.Length() - 9 - q.Length() - 1);
    bool sk = false; for(auto &s : skips) if(s != "" && src.BeginsWith(s)) sk = true;
    if(sk){ nSkip++; continue; }
    const bool inclAxis = q.EndsWith("_incl");
    const double lo = 80., hi = inclAxis ? 400. : bHi;
    TH1 *st = byName.count("h_statRel_" + q) ? byName["h_statRel_" + q] : nullptr;
    Fit f = fit(h, st, lo, hi); if(!f.ok){ printf("WARNING: %s not fitted, left as is\n", n.Data()); continue; }
    // first and last reported bin centres
    double xA = -1., xB = -1.;
    for(int i = 1; i <= h->GetNbinsX(); i++){ const double xl = h->GetXaxis()->GetBinLowEdge(i); if(xl < lo - 1e-6 || xl >= hi - 1e-6) continue; if(xA < 0.) xA = h->GetBinCenter(i); xB = h->GetBinCenter(i); }
    auto val = [&](double x){ x = TMath::Max(xA, TMath::Min(xB, x)); return f.a + f.b*L(x); };
    const double eA = fabs(val(xA)), eB = fabs(val(xB));
    for(int i = 0; i <= h->GetNbinsX() + 1; i++){
      const double x = h->GetBinCenter(i), xc = TMath::Max(xA, TMath::Min(xB, x));
      const double chord = xB > xA ? eA + (eB - eA)*(L(xc) - L(xA))/(L(xB) - L(xA)) : eA;
      const double v = TMath::Max(fabs(val(x)), chord);
      const double xl = h->GetXaxis()->GetBinLowEdge(i);
      if(i >= 1 && i <= h->GetNbinsX() && xl >= lo - 1e-6 && xl < hi - 1e-6 && h->GetBinContent(i) > 0.){
        const double d = fabs(v - h->GetBinContent(i)); if(d > worst){ worst = d; worstN = Form("%s at %.0f GeV: %.3f -> %.3f", n.Data(), x, h->GetBinContent(i), v); } }
      h->SetBinContent(i, v); h->SetBinError(i, 0.);
    }
    nSm++;
  }
  int nTot = 0;
  for(auto &pq : perQ){
    TH1 *t = byName.count("h_sysRel_total_" + pq.first) ? byName["h_sysRel_total_" + pq.first] : nullptr; if(!t) continue;
    for(int i = 0; i <= t->GetNbinsX() + 1; i++){ double s2 = 0.; for(auto h : pq.second) s2 += pow(h->GetBinContent(i), 2); t->SetBinContent(i, sqrt(s2)); }
    nTot++;
  }
  TFile *fo = TFile::Open(out, "RECREATE");
  for(auto o : objs) o->Write(o->GetName());
  TNamed("smoothedSources", Form("every source except %s smoothed %s, weights 1/statRel^2, monotonic envelope (tools/smoothSysSources.C, 2026-11-19), from %s", skip.Data(), invForm ? "a + b (100/pT)" : "a + b ln(pT/100)", gSystem->BaseName(in))).Write();
  fo->Close();
  printf("%s: smoothed %d source histograms, skipped %d (%s), rebuilt %d totals; largest change %s\n", gSystem->BaseName(out), nSm, nSkip, skip.Data(), nTot, worstN.Data());
}
