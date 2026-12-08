// Joint ptRel x muon-pT fit of the pp PF muon-tagged jets (2026-10-09, user: the
// pp b fraction does not match PYTHIA; studyPPFitVsPythia_PF.C found the ptRel
// fit and the muon-pT shape disagree on the b fraction). Uses the
// h_muptrel_mupt_recoJetPt_inclRecoMuonTag_triggerOn[_<flavor>] TH3D of the
// 2026-10-09 pp and PYTHIA scans (headers/AnalysisSetup/ptRelMuPt3D.h).
// Per jet-pT window, data D(ptRel, pT_mu) vs f_b B + (1 - f_b) L, B = b + bGS at the
// natural share, L = c + udsg at the MC c share, both axis-smeared jointly in
// (ptRel, pT_mu) by the nominal per-window sigma (toy: DeltaR = ptRel / pT_mu,
// Gaussian (sigma, sigma) axis offset, cone 0.4). Fit region ptRel 0-3 GeV (the
// nominal edge) x pT_mu 15-150 GeV; chi2 with data and template errors; grid scan.
//   ptRel only     f_b from the ptRel projection (= the nominal fit, binned)
//   muPt only      f_b from the pT_mu projection
//   joint          f_b from the 2D
//   joint + aB     B reweighted by (pT_mu/25)^aB (renormalized): b muon-pT shape free
//   joint + aB aL  and L by (pT_mu/25)^aL
//   joint + a      ONE tilt a = aB = aL: a common muon-pT (or jet-pT) scale difference
// Then ptRel-only fits in muon-pT slices and above muon-pT cuts: fitted purity vs PYTHIA truth.
// f_b is converted to the 0-5 GeV purity as purityFull() does; PYTHIA truth beside it.
// Usage, from src/plots/bPurity/:  root -l -b -q studyPtRelMuPtJointFit_pp_PF.C
#include "TFile.h"
#include "TH3D.h"
#include "TH2D.h"
#include "TRandom3.h"
#include "../../../headers/functions/caloJetBPurityFit_pp.h"   // axisSigmaPPPFFor, setJetCollection

namespace jf {
const char *dataFile = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/pp/pp_SingleMuon_manualJEC_mu12_pTmu-15to999_tight_deltaR-40_mu12TriggerEfficiencyCorrection_jetTrkMaxFilter_WDecayFilter_2026-10-9.root";
const char *mcFile   = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/PYTHIA/PYTHIA_DiJet_manualJEC_pThat-15_mu12_pTmu-15to999_tight_vzReweight_jetTrkMaxFilter_removeHYDJETjet0p35CutOnGen_WDecayFilter_axisSmearScan_genMuTagFix_2026-10-9.root";
const char *h3Name = "h_muptrel_mupt_recoJetPt_inclRecoMuonTag_triggerOn";
const double xE[] = {0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 5.0}; const int NX = 9;   // ptRel; fit uses the first 6 (0-3)
const int NXfit = 6;
const double yE[] = {15, 17.5, 20, 22.5, 25, 27.5, 30, 35, 40, 50, 60, 80, 150}; const int NY = 12;
int uid = 0;
// ptRel x pT_mu of one histogram over a jet-pT window, on the 0.1 GeV x scan pT_mu axes
TH2D* proj2(TFile *f, const char *name, double lo, double hi){
  TH3D *h = nullptr; f->GetObject(name, h); if(!h){ printf("ERROR: %s missing\n", name); return nullptr; }
  h->GetZaxis()->SetRange(h->GetZaxis()->FindBin(lo + 1e-6), h->GetZaxis()->FindBin(hi - 1e-6));
  TH2D *q = (TH2D*) h->Project3D("yx"); TH2D *p = (TH2D*) q->Clone(Form("p2_%d", uid++)); p->SetDirectory(nullptr); delete q; h->GetZaxis()->SetRange(0, 0);
  for(int i = 0; i <= p->GetNbinsX() + 1; i++) for(int j = 0; j <= p->GetNbinsY() + 1; j++) if(p->GetBinContent(i, j) < 0) p->SetBinContent(i, j, 0);
  return p;
}
TH2D* sumFl(TFile *f, std::vector<const char*> fl, double lo, double hi){ TH2D *s = nullptr; for(auto x : fl){ TH2D *p = proj2(f, Form("%s_%sJets", h3Name, x), lo, hi); if(!s) s = p; else { s->Add(p); delete p; } } return s; }
// joint axis-smearing toy on the fine 2D; keeps each fine bin's relative error
TH2D* smear2(TH2D *h, double sig, unsigned seed){
  TH2D *o = (TH2D*) h->Clone(Form("sm%d", uid++)); o->SetDirectory(nullptr); o->Reset();
  if(sig <= 0){ o->Add(h); return o; }
  TRandom3 r(seed); const int N = 400000; double x, y;
  for(int i = 0; i < N; i++){ h->GetRandom2(x, y, &r); if(y <= 0) continue; double d = x/y, a = r.Uniform(0, 2*TMath::Pi());
    double u = d*cos(a) + r.Gaus(0, sig), v = d*sin(a) + r.Gaus(0, sig), dd = sqrt(u*u + v*v); if(dd < 0.4) o->Fill(y*dd, y); }
  o->Scale(h->Integral()/o->Integral());
  for(int i = 1; i <= o->GetNbinsX(); i++) for(int j = 1; j <= o->GetNbinsY(); j++){ double c0 = h->GetBinContent(i, j), e0 = h->GetBinError(i, j);
    o->SetBinError(i, j, c0 > 0 ? o->GetBinContent(i, j)*e0/c0 : 0.); }
  return o;
}
// fine 2D -> analysis bins (by bin centre), as a flat array [ix][iy] with errors
struct Grid { double c[NX][NY] = {{0}}, e2[NX][NY] = {{0}}; };
Grid toGrid(TH2D *h){
  Grid g; TAxis X(NX, xE), Y(NY, yE);
  for(int i = 1; i <= h->GetNbinsX(); i++) for(int j = 1; j <= h->GetNbinsY(); j++){
    int a = X.FindBin(h->GetXaxis()->GetBinCenter(i)) - 1, b = Y.FindBin(h->GetYaxis()->GetBinCenter(j)) - 1;
    if(a < 0 || a >= NX || b < 0 || b >= NY) continue; g.c[a][b] += h->GetBinContent(i, j); g.e2[a][b] += pow(h->GetBinError(i, j), 2); }
  return g;
}
double yC(int b){ return 0.5*(yE[b] + yE[b+1]); }
// template reweighted by (pT_mu/25)^alpha, normalized over the fit region; shares s05 = (fit region) / (ptRel 0-5)
struct Tw { double c[NX][NY], e2[NX][NY]; double s05; };
Tw weight(const Grid &g, double al){
  Tw t; double nFit = 0, n05 = 0;
  for(int a = 0; a < NX; a++) for(int b = 0; b < NY; b++){ double w = pow(yC(b)/25., al); t.c[a][b] = g.c[a][b]*w; t.e2[a][b] = g.e2[a][b]*w*w; n05 += t.c[a][b]; if(a < NXfit) nFit += t.c[a][b]; }
  for(int a = 0; a < NX; a++) for(int b = 0; b < NY; b++){ t.c[a][b] /= nFit; t.e2[a][b] /= nFit*nFit; }
  t.s05 = nFit/n05; return t;
}
// chi2 of data vs f B + (1-f) L over the fit region; mode 0 = 2D, 1 = ptRel projection, 2 = pT_mu projection
double chi2(const Grid &D, const Tw &B, const Tw &L, double f, int mode, int &ndf){
  double N = 0; for(int a = 0; a < NXfit; a++) for(int b = 0; b < NY; b++) N += D.c[a][b];
  double c = 0; ndf = 0;
  auto term = [&](double d, double ed2, double m, double em2){ double e2 = ed2 + N*N*em2; if(e2 <= 0 || (d <= 0 && m <= 0)) return 0.; ndf++; return pow(d - N*m, 2)/e2; };
  if(mode == 0){ for(int a = 0; a < NXfit; a++) for(int b = 0; b < NY; b++) c += term(D.c[a][b], D.e2[a][b], f*B.c[a][b] + (1-f)*L.c[a][b], f*f*B.e2[a][b] + (1-f)*(1-f)*L.e2[a][b]); }
  else if(mode == 1){ for(int a = 0; a < NXfit; a++){ double d = 0, ed = 0, m = 0, em = 0; for(int b = 0; b < NY; b++){ d += D.c[a][b]; ed += D.e2[a][b]; m += f*B.c[a][b] + (1-f)*L.c[a][b]; em += f*f*B.e2[a][b] + (1-f)*(1-f)*L.e2[a][b]; } c += term(d, ed, m, em); } }
  else { for(int b = 0; b < NY; b++){ double d = 0, ed = 0, m = 0, em = 0; for(int a = 0; a < NXfit; a++){ d += D.c[a][b]; ed += D.e2[a][b]; m += f*B.c[a][b] + (1-f)*L.c[a][b]; em += f*f*B.e2[a][b] + (1-f)*(1-f)*L.e2[a][b]; } c += term(d, ed, m, em); } }
  return c;
}
// purity over ptRel 0-5 from the in-region fraction (purityFull)
double purity05(const Grid &D, const Tw &B, double f){
  double nFit = 0, n05 = 0; for(int a = 0; a < NX; a++) for(int b = 0; b < NY; b++){ n05 += D.c[a][b]; if(a < NXfit) nFit += D.c[a][b]; }
  return f*nFit/B.s05/n05;
}
struct Best { double f = 0, aB = 0, aL = 0, c = 1e30; int ndf = 0; };
} // namespace jf
using namespace jf;

void studyPtRelMuPtJointFit_pp_PF(){
  setJetCollection("PFJets");
  TFile *fD = TFile::Open(dataFile), *fM = TFile::Open(mcFile);
  if(!fD || !fM){ printf("ERROR: inputs\n"); return; }
  const double win[][2] = {{80,100},{100,120},{120,150},{150,200},{200,300}};
  printf("pp PF, fit region ptRel 0-3 x pT_mu 15-150; purity over ptRel 0-5 (pT_mu > 15); chi2/ndf\n");
  printf(" window  truth | ptRel only    | muPt only     | joint 2D      | joint + aB               | joint + aB + aL\n");
  for(auto &w : win){
    const double lo = w[0], hi = w[1], sg = axisSigmaPPPFFor(lo, hi);
    TH2D *d = proj2(fD, h3Name, lo, hi), *b = sumFl(fM, {"b", "bGS"}, lo, hi), *l = sumFl(fM, {"c", "u", "d", "s", "g"}, lo, hi);
    if(!d || !b || !l) return;
    const double truth = b->Integral()/(b->Integral() + l->Integral());   // muon pT > 15, all ptRel in the histogram
    TH2D *bs = smear2(b, sg, 11 + (unsigned) lo), *ls = smear2(l, sg, 23 + (unsigned) lo);
    Grid D = toGrid(d), Bg = toGrid(bs), Lg = toGrid(ls);
    printf(" %3.0f-%-3.0f %.3f |", lo, hi, truth);
    // fixed shapes: ptRel only, muPt only, joint
    Tw B0 = weight(Bg, 0.), L0 = weight(Lg, 0.);
    for(int mode : {1, 2, 0}){ Best bb; for(double f = 0.; f <= 1.0001; f += 0.002){ int n; double c = chi2(D, B0, L0, f, mode, n); if(c < bb.c){ bb.c = c; bb.f = f; bb.ndf = n - 1; } }
      printf(" %.3f %5.1f/%-3d|", purity05(D, B0, bb.f), bb.c, bb.ndf); }
    // aB free
    { Best bb; for(double aB = -1.5; aB <= 1.5001; aB += 0.05){ Tw B = weight(Bg, aB); for(double f = 0.; f <= 1.0001; f += 0.004){ int n; double c = chi2(D, B, L0, f, 0, n); if(c < bb.c){ bb.c = c; bb.f = f; bb.aB = aB; bb.ndf = n - 2; } } }
      Tw B = weight(Bg, bb.aB); printf(" %.3f aB %+.2f %5.1f/%-3d|", purity05(D, B, bb.f), bb.aB, bb.c, bb.ndf); }
    // aB, aL free
    { Best bb; for(double aB = -1.5; aB <= 1.5001; aB += 0.1){ Tw B = weight(Bg, aB); for(double aL = -1.0; aL <= 1.0001; aL += 0.1){ Tw L = weight(Lg, aL); for(double f = 0.; f <= 1.0001; f += 0.005){ int n; double c = chi2(D, B, L, f, 0, n); if(c < bb.c){ bb.c = c; bb.f = f; bb.aB = aB; bb.aL = aL; bb.ndf = n - 3; } } } }
      Tw B = weight(Bg, bb.aB); printf(" %.3f aB %+.1f aL %+.1f %5.1f/%-3d\n", purity05(D, B, bb.f), bb.aB, bb.aL, bb.c, bb.ndf); }
    // common tilt (scale-like)
    { Best bb; for(double a = -1.0; a <= 1.0001; a += 0.05){ Tw B = weight(Bg, a), L = weight(Lg, a); for(double f = 0.; f <= 1.0001; f += 0.004){ int n; double c = chi2(D, B, L, f, 0, n); if(c < bb.c){ bb.c = c; bb.f = f; bb.aB = a; bb.ndf = n - 2; } } }
      Tw B = weight(Bg, bb.aB); printf("         joint + common tilt a = aB = aL: purity %.3f, a %+.2f, chi2 %.1f/%d\n", purity05(D, B, bb.f), bb.aB, bb.c, bb.ndf); }
    // ptRel-only fits in muon-pT slices (rows of the analysis grid)
    { const int sl[][2] = {{0,2},{2,4},{4,6},{6,8},{8,10},{10,12}};   // 15-20, 20-25, 25-30, 30-40, 40-60, 60-150
      printf("         muon-pT slices, ptRel-only fit: purity / truth (data fraction of the window):\n          ");
      double nAll = 0; for(int a = 0; a < NX; a++) for(int j = 0; j < NY; j++) nAll += D.c[a][j];
      for(auto &q : sl){
        Grid Ds, Bs, Ls;
        for(int a = 0; a < NX; a++) for(int j = q[0]; j < q[1]; j++){ Ds.c[a][j] = D.c[a][j]; Ds.e2[a][j] = D.e2[a][j]; Bs.c[a][j] = Bg.c[a][j]; Bs.e2[a][j] = Bg.e2[a][j]; Ls.c[a][j] = Lg.c[a][j]; Ls.e2[a][j] = Lg.e2[a][j]; }
        double nb = 0, nl = 0, nd = 0; for(int a = 0; a < NX; a++) for(int j = q[0]; j < q[1]; j++){ nb += Bs.c[a][j]; nl += Ls.c[a][j]; nd += Ds.c[a][j]; }
        Tw B = weight(Bs, 0.), L = weight(Ls, 0.); Best bb;
        for(double f = 0.; f <= 1.0001; f += 0.002){ int n; double c = chi2(Ds, B, L, f, 1, n); if(c < bb.c){ bb.c = c; bb.f = f; } }
        const double tr = nb/(nb + nl);
        printf("  %3.0f-%-3.0f %.2f/%.2f=%.2f (%.2f)", yE[q[0]], yE[q[1]], purity05(Ds, B, bb.f), tr, purity05(Ds, B, bb.f)/tr, nd/nAll);
      }
      printf("\n"); }
    // cumulative muon-pT cuts: ptRel-only fit above each cut
    { printf("         muon pT cut, ptRel-only fit: purity / truth (data kept):");
      double nAll = 0; for(int a = 0; a < NX; a++) for(int j = 0; j < NY; j++) nAll += D.c[a][j];
      for(int jc : {0, 2, 4, 6, 8}){
        Grid Ds, Bs, Ls;
        for(int a = 0; a < NX; a++) for(int j = jc; j < NY; j++){ Ds.c[a][j] = D.c[a][j]; Ds.e2[a][j] = D.e2[a][j]; Bs.c[a][j] = Bg.c[a][j]; Bs.e2[a][j] = Bg.e2[a][j]; Ls.c[a][j] = Lg.c[a][j]; Ls.e2[a][j] = Lg.e2[a][j]; }
        double nb = 0, nl = 0, nd = 0; for(int a = 0; a < NX; a++) for(int j = jc; j < NY; j++){ nb += Bs.c[a][j]; nl += Ls.c[a][j]; nd += Ds.c[a][j]; }
        Tw B = weight(Bs, 0.), L = weight(Ls, 0.); Best bb;
        for(double f = 0.; f <= 1.0001; f += 0.002){ int n; double c = chi2(Ds, B, L, f, 1, n); if(c < bb.c){ bb.c = c; bb.f = f; bb.ndf = n - 1; } }
        const double pu = purity05(Ds, B, bb.f), tr = nb/(nb + nl);
        printf("  >%2.0f: %.2f/%.2f=%.2f chi2 %.1f/%d (%.2f)", yE[jc], pu, tr, pu/tr, bb.c, bb.ndf, nd/nAll);
      }
      printf("\n"); }
    delete d; delete b; delete l; delete bs; delete ls;
  }
}
