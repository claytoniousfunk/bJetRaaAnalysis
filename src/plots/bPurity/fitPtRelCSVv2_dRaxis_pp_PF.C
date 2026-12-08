// Does the ptRel purity or the CSVv2 purity survive once the jet-axis smearing is free and
// constrained by the muon-jet DeltaR? pp PF (2026-10-24, user: "run the joint ptRel x CSVv2 fit with
// a free axis-smearing nuisance constrained by the muon-jet dR, with PYTHIA tagger shapes, to see
// whether the ptRel purity or the CSVv2 one survives").
//
// The two purities disagree: ptRel alone 0.52-0.61, ptRel x CSVv2 with PYTHIA's tagger shapes
// ("MC" model of fitPtRelCSVv2_2D_pp_PF.C) 0.32-0.42, and the data reject the latter (deviance
// 130-260 / 38). Either PYTHIA's ptRel shapes are off (jet axis, seen in the muon-jet DeltaR) or its
// tagger shapes are. Here the axis smearing sigma of every flavor's templates is scanned, and DeltaR
// says which sigma the data allow.
//
// PROFILE IN SIGMA, per jet-pT window (80-300 GeV), sigma = 0 .. 0.030 in steps of 0.0025:
//   ptRel x CSVv2   4 CSVv2 categories x ptRel 0-5 GeV (0.5 GeV), the likelihood, Barlow-Beeston lite
//                   and PYTHIA c share of fitPtRelCSVv2_2D_pp_PF.C (included). ptRel templates smeared
//                   by sigma through the scan's axisSmear grid (0, 0.01, 0.02, ...: linear in between,
//                   as the nominal fits), the same ratio in every CSVv2 category. Two models:
//                     "ptRel"  CSVv2 summed (1D), f_b free
//                     "MC"     2D, PYTHIA tagger shapes, f_b free -- the CSVv2 information
//   DeltaR          data h_muJetDr_recoJetPt vs PYTHIA b (+ g->bb) and c + light h_muJetDr_recoJetPt_<fl>_T0,
//                   each toy-smeared by sigma (isotropic Gaussian axis offset, DeltaR < 0.4 kept, as
//                   tuneAxisSmear_dR_PF_pp.C), mixed at the b fraction f_b, shape chi2 over
//                   0 < DeltaR < 0.4 in 0.005 bins with data and MC errors
//   joint           at each sigma, f_b minimising deviance(model) + chi2(DeltaR); then profiled over sigma
// The DeltaR jets ARE the ptRel jets (the same muon-tagged triggered jets), so the joint sum counts
// them twice: it is a consistency test, not a likelihood. Read it per observable: which sigma DeltaR
// allows (its own minimum over sigma and f_b), and whether the "MC" model fits the data at that sigma.
// Closure: PYTHIA pseudo-data (Asimov) at sigma_true = 0.005 and PYTHIA's own b fraction, through the
// same scan.
//
// Output: figures/bPurity/PFJets_pp/csvV2_2D/dRaxisProfile_fit5.pdf (+ the printed tables)
// Usage, from src/plots/bPurity/:  root -l -b -q fitPtRelCSVv2_dRaxis_pp_PF.C
#include "fitPtRelCSVv2_2D_pp_PF.C"
#include "TRandom3.h"

namespace pdr {
using namespace p2d;
const int NSG = 13;
double sgGrid[NSG];
const double drMax = 0.4;
const int drRebin = 2;   // 0.0025 -> 0.005

// per window: data DeltaR and the smeared PYTHIA b / light+c DeltaR at every grid sigma
struct DRW { TH1D *d = nullptr, *b[NSG] = {}, *l[NSG] = {}; };
DRW DW[NW];

TH1D* pjDR(TH2 *h, double lo, double hi, const char *n){
  TH1D *p = h->ProjectionX(n, h->GetYaxis()->FindBin(lo + 1e-6), h->GetYaxis()->FindBin(hi - 1e-6)); p->SetDirectory(nullptr); p->Rebin(drRebin); return p;
}
// toy-smeared DeltaR; errors = the unsmeared histogram's relative errors (MC statistics), not the toy's
TH1D* smearDR(TH1D *dr, double sig, const char *n){
  TH1D *o = (TH1D*) dr->Clone(n); o->SetDirectory(nullptr);
  if(sig > 0.){
    o->Reset(); TRandom3 r(777); const int N = 400000;
    for(int i = 0; i < N; i++){ const double d = dr->GetRandom(&r), a = r.Uniform(0., 2.*TMath::Pi());
      const double x = d*cos(a) + r.Gaus(0., sig), y = d*sin(a) + r.Gaus(0., sig), dd = sqrt(x*x + y*y); if(dd < drMax) o->Fill(dd); }
    o->Scale(dr->Integral(1, dr->FindBin(drMax - 1e-6))/o->Integral());
  }
  for(int i = 1; i <= o->GetNbinsX(); i++){ const double c = dr->GetBinContent(i); o->SetBinError(i, c > 0. ? o->GetBinContent(i)*dr->GetBinError(i)/c : 0.); }
  return o;
}
bool buildDR(TFile *fD, TFile *fM){
  TH2 *D = (TH2*) fD->Get("h_muJetDr_recoJetPt");
  if(!D){ printf("ERROR: h_muJetDr_recoJetPt\n"); return false; }
  for(int w = 0; w < NW; w++){
    DW[w].d = pjDR(D, wLo[w], wHi[w], Form("drD%d", w));
    TH1D *b = nullptr, *l = nullptr;
    for(int F = 0; F < NF; F++) for(const char *fl : flMembers[F]){
      TH2 *h = (TH2*) fM->Get(Form("h_muJetDr_recoJetPt_%s_T0", fl)); if(!h){ printf("ERROR: h_muJetDr_recoJetPt_%s_T0\n", fl); return false; }
      TH1D *p = pjDR(h, wLo[w], wHi[w], Form("drM%d_%s", w, fl));
      TH1D *&t = F == 0 ? b : l; if(!t) t = p; else { t->Add(p); delete p; }
    }
    for(int s = 0; s < NSG; s++){ DW[w].b[s] = smearDR(b, sgGrid[s], Form("drB%d_%d", w, s)); DW[w].l[s] = smearDR(l, sgGrid[s], Form("drL%d_%d", w, s)); }
    delete b; delete l;
  }
  return true;
}
// DeltaR shape chi2 of 'data' (counts) vs the mix at b fraction fb, smearing grid index s
double chiDR(TH1D *data, int w, int s, double fb){
  TH1D *b = DW[w].b[s], *l = DW[w].l[s];
  const int i2 = data->FindBin(drMax - 1e-6);
  const double nd = data->Integral(1, i2), nb = b->Integral(1, i2), nl = l->Integral(1, i2);
  double c = 0.;
  for(int i = 1; i <= i2; i++){
    const double m = fb*b->GetBinContent(i)/nb + (1. - fb)*l->GetBinContent(i)/nl;
    const double e2 = pow(data->GetBinError(i)/nd, 2) + pow(fb*b->GetBinError(i)/nb, 2) + pow((1. - fb)*l->GetBinError(i)/nl, 2);
    if(e2 > 0.) c += pow(data->GetBinContent(i)/nd - m, 2)/e2;
  }
  return c;
}
// templates and data of every window at one sigma (buildWindows with sigma fixed)
bool buildAt(TFile *fD, TFile *fM, double sigma){
  for(int w = 0; w < NW; w++) W[w] = Win();
  for(int w = 0; w < NW; w++){
    Win &X = W[w]; X.sigma = sigma;
    double dE2[KMAX][NPR] = {};
    if(!fillCounts(fD, {h3}, wLo[w], wHi[w], X.d, dE2)) return false;
    for(int F = 0; F < NF; F++){
      double ratio[NPR]; if(!smearRatio(fM, flMembers[F], wLo[w], wHi[w], sigma, ratio)) return false;
      std::vector<TString> nm; for(const char *fl : flMembers[F]) nm.push_back(Form("%s_%s", h3, fl));
      if(!fillCounts(fM, nm, wLo[w], wHi[w], X.t[F].n, X.t[F].e2, ratio)) return false;
      for(int k = 0; k < K; k++) for(int j = 0; j < nPR; j++){ if(X.t[F].n[k][j] < 0.) X.t[F].n[k][j] = 0.; X.t[F].tot += X.t[F].n[k][j]; }
      for(int k = 0; k < K; k++){ double s = 0; for(int j = 0; j < nPR; j++) s += X.t[F].n[k][j]; X.t[F].eps[k] = s/X.t[F].tot; }
    }
    X.truthB = X.t[0].tot/(X.t[0].tot + X.t[1].tot + X.t[2].tot);
    X.rc = X.t[1].tot/(X.t[1].tot + X.t[2].tot);
    double s = 0.; for(int k = 0; k < K; k++) for(int j = 0; j < nPR; j++) s += X.d[k][j]; X.nData = s;
  }
  return true;
}
// deviance of model M at fixed f_b (the only free parameter of "ptRel" and "MC" with r fixed)
double devAt(const Model &M, Win &w, const double (*data)[NPR], double fb){
  cur = &M; cw = &w; cd = data; Kf = M.oneD ? 1 : K;
  double p[2 + 3*(KMAX-1)] = {}; p[0] = fb; p[1] = w.rc;
  double dev = 0.; nllCore(p, &dev); return dev;
}

struct Scan { double fb[2][NSG], dev[2][NSG], drBest[NSG], drMin[NSG], jFb[2][NSG], jTot[2][NSG], jDev[2][NSG], jDR[2][NSG]; int ndf[2]; };
// the profile over sigma for one window; ptD = ptRel x CSVv2 data (counts), drD = DeltaR data
void scanWin(TFile *fD, TFile *fM, int w, Scan &S, const double (*ptOverride)[NSG][KMAX][NPR] = nullptr, TH1D *drOverride = nullptr){
  for(int s = 0; s < NSG; s++){
    if(!buildAt(fD, fM, sgGrid[s])) return;
    Win &X = W[w];
    const double (*data)[NPR] = ptOverride ? (*ptOverride)[s] : X.d;
    // the "MC" model and "ptRel" alone: f_b by a fine grid scan (one free parameter)
    for(int m = 0; m < 2; m++){
      const Model &M = models[m];
      double bD = 1e30, bF = 0.;
      for(double f = 0.10; f <= 0.95 + 1e-9; f += 0.0025){ const double d = devAt(M, X, data, f); if(d < bD){ bD = d; bF = f; } }
      S.fb[m][s] = bF; S.dev[m][s] = bD; S.ndf[m] = (M.oneD ? 1 : K)*nFit - 1;
      double jB = 1e30, jF = 0., jDv = 0., jDr = 0.;
      for(double f = 0.10; f <= 0.95 + 1e-9; f += 0.0025){ const double d = devAt(M, X, data, f), c = chiDR(drOverride ? drOverride : DW[w].d, w, s, f); if(d + c < jB){ jB = d + c; jF = f; jDv = d; jDr = c; } }
      S.jFb[m][s] = jF; S.jTot[m][s] = jB; S.jDev[m][s] = jDv; S.jDR[m][s] = jDr;
    }
    double bC = 1e30, bF = 0.;
    for(double f = 0.0; f <= 1.0 + 1e-9; f += 0.0025){ const double c = chiDR(drOverride ? drOverride : DW[w].d, w, s, f); if(c < bC){ bC = c; bF = f; } }
    S.drBest[s] = bF; S.drMin[s] = bC;
  }
}
int argMin(const double *v){ int m = 0; for(int s = 1; s < NSG; s++) if(v[s] < v[m]) m = s; return m; }
void printScan(int w, const Scan &S, const char *tag){
  const int nDR = DW[w].d->FindBin(drMax - 1e-6) - 1;
  printf("\n  %3.0f-%3.0f GeV %s  (ndf: ptRel %d, MC %d, DeltaR %d)\n", wLo[w], wHi[w], tag, S.ndf[0], S.ndf[1], nDR);
  printf("   sigma  | ptRel only: f_b  dev  | MC tagger: f_b  dev   | DeltaR alone: f_b  chi2 | joint MC+DeltaR: f_b  dev + chi2 | joint ptRel+DeltaR: f_b  dev + chi2\n");
  for(int s = 0; s < NSG; s++)
    printf("   %.4f |        %.3f %6.1f |       %.3f %6.1f |          %.3f %6.1f |          %.3f %6.1f + %6.1f |           %.3f %6.1f + %6.1f\n", sgGrid[s],
           S.fb[0][s], S.dev[0][s], S.fb[1][s], S.dev[1][s], S.drBest[s], S.drMin[s], S.jFb[1][s], S.jDev[1][s], S.jDR[1][s], S.jFb[0][s], S.jDev[0][s], S.jDR[0][s]);
  const int a = argMin(S.drMin), b = argMin(S.jTot[1]), c = argMin(S.jTot[0]);
  printf("   minima: DeltaR alone sigma %.4f (f_b %.3f, chi2 %.1f/%d) | joint MC+DeltaR sigma %.4f f_b %.3f (MC dev %.1f/%d, DeltaR %.1f) | joint ptRel+DeltaR sigma %.4f f_b %.3f (dev %.1f/%d, DeltaR %.1f)\n",
         sgGrid[a], S.drBest[a], S.drMin[a], nDR - 1, sgGrid[b], S.jFb[1][b], S.jDev[1][b], S.ndf[1], S.jDR[1][b], sgGrid[c], S.jFb[0][c], S.jDev[0][c], S.ndf[0], S.jDR[0][c]);
}
} // namespace pdr

void fitPtRelCSVv2_dRaxis_pp_PF(){
  using namespace pdr;
  setCats("4cat"); nFit = nPR;   // ptRel 0-5 GeV
  for(int s = 0; s < NSG; s++) sgGrid[s] = 0.0025*s;
  setJetCollection("PFJets"); initPlotStyle();
  TFile *fD = TFile::Open(Form("%s/%s", repo, dataName)), *fM = TFile::Open(Form("%s/%s", repo, mcName));
  if(!fD || !fM || fD->IsZombie() || fM->IsZombie()){ printf("ERROR: inputs\n"); return; }
  if(!buildDR(fD, fM)) return;

  // ---- closure: Asimov PYTHIA pseudo-data at sigma_true = 0.005 (grid index 2), PYTHIA b fraction
  const int sT = 2;
  printf("\nCLOSURE: PYTHIA pseudo-data at sigma = %.4f, PYTHIA b fraction\n", sgGrid[sT]);
  for(int w : {0, 2}){
    if(!buildAt(fD, fM, sgGrid[sT])) return;
    const double fT = W[w].truthB, nD = W[w].nData;
    // ptRel x CSVv2 pseudo-data: the templates at sigma_true, PYTHIA mix, the data's size (fixed over the scan)
    static double ps[NSG][KMAX][NPR];
    double one[NF][KMAX]; for(int F = 0; F < NF; F++) for(int k = 0; k < K; k++) one[F][k] = 1.;
    double pd[KMAX][NPR]; asimov(W[w], one, pd);
    for(int s = 0; s < NSG; s++) for(int k = 0; k < K; k++) for(int j = 0; j < nPR; j++) ps[s][k][j] = pd[k][j];
    // DeltaR pseudo-data: the smeared mix at sigma_true and the truth b fraction, the data's errors
    TH1D *dr = (TH1D*) DW[w].d->Clone(Form("drAsimov%d", w)); dr->SetDirectory(nullptr);
    const int i2 = dr->FindBin(drMax - 1e-6); const double nd = DW[w].d->Integral(1, i2), nb = DW[w].b[sT]->Integral(1, i2), nl = DW[w].l[sT]->Integral(1, i2);
    for(int i = 1; i <= i2; i++){ dr->SetBinContent(i, nd*(fT*DW[w].b[sT]->GetBinContent(i)/nb + (1. - fT)*DW[w].l[sT]->GetBinContent(i)/nl)); dr->SetBinError(i, sqrt(dr->GetBinContent(i))); }
    Scan S; scanWin(fD, fM, w, S, &ps, dr);
    printScan(w, S, Form("CLOSURE (truth f_b %.3f, sigma %.4f; %.0f jets)", fT, sgGrid[sT], nD));
    delete dr;
  }

  // ---- data
  printf("\nDATA\n");
  Scan SD[NW];
  for(int w = 0; w < NW; w++){ scanWin(fD, fM, w, SD[w]); printScan(w, SD[w], "DATA"); }

  // ---- figure: per window, f_b vs sigma (top) and Delta chi2 vs sigma (bottom)
  TCanvas *cv = new TCanvas("cvDR", "", 2200, 1000);
  const double lm = 0.06, rm = 0.02, bm = 0.12, tm = 0.09;
  GridPads g = makeGridPads(cv, NW, 2, lm, rm, bm, tm);
  const double inner = 1. - bm - tm, yS = bm + 0.45*inner;
  const char *hexC[4] = {hexData, okabeHex[6], okabeHex[1], okabeHex[3]};   // ptRel, MC tagger, DeltaR, joint
  TLegend *lg = nullptr, *lg2 = nullptr;
  for(int w = 0; w < NW; w++){
    TPad *pt = g.at(w, 0), *pb = g.at(w, 1);
    const double x1 = pt->GetXlowNDC(), x2 = x1 + pt->GetWNDC();
    pt->SetPad(x1, yS, x2, 1.); pt->SetTopMargin(tm/(1. - yS)); pt->SetBottomMargin(0.);
    pb->SetPad(x1, 0., x2, yS); pb->SetBottomMargin(bm/yS); pb->SetTopMargin(0.);
    const Scan &S = SD[w];
    TGraph *gP = new TGraph(NSG), *gM = new TGraph(NSG), *gR = new TGraph(NSG), *gJ = new TGraph(NSG);
    TGraph *cR = new TGraph(NSG), *cJ = new TGraph(NSG), *cM = new TGraph(NSG);
    const double mR = S.drMin[argMin(S.drMin)], mJ = S.jTot[1][argMin(S.jTot[1])], mM = S.dev[1][argMin(S.dev[1])];
    for(int s = 0; s < NSG; s++){
      const double x = 1e3*sgGrid[s];
      gP->SetPoint(s, x, S.fb[0][s]); gM->SetPoint(s, x, S.fb[1][s]); gR->SetPoint(s, x, S.drBest[s]); gJ->SetPoint(s, x, S.jFb[1][s]);
      cR->SetPoint(s, x, S.drMin[s] - mR); cJ->SetPoint(s, x, S.jTot[1][s] - mJ); cM->SetPoint(s, x, S.dev[1][s] - mM);
    }
    pt->cd();
    TH1F *fr = gPad->DrawFrame(0., 0., 20., 1.05); /* sigma > 0.02 is excluded by DeltaR everywhere */ g.styleFrame(fr, w, 0, 0.05); fr->GetXaxis()->SetLabelSize(0.); fr->GetYaxis()->SetLabelSize(w == 0 ? 0.055 : 0.);
    TGraph *gs[4] = {gP, gM, gR, gJ}; const int mk[4] = {markFilledCircle, markFilledSquare, markFilledDiamond, 34};
    for(int i = 0; i < 4; i++){ TColor::GetColor(hexC[i]); gs[i]->SetLineColor(TColor::GetColor(hexC[i])); gs[i]->SetMarkerColor(TColor::GetColor(hexC[i])); gs[i]->SetMarkerStyle(mk[i]); gs[i]->SetMarkerSize(1.6); gs[i]->SetLineWidth(3); gs[i]->Draw("LP SAME"); }
    g.text(w, 0, 0.10, Form("%.0f-%.0f GeV", wLo[w], wHi[w]), 0.060);
    if(w == 0){ lg = makeLegend(0.06, 0.03, 0.99, 0.36, 0.050);
      lg->AddEntry(gP, "#it{p}_{T}^{rel} only", "lp"); lg->AddEntry(gM, "#it{p}_{T}^{rel} #times CSVv2, PYTHIA tagger", "lp");
      lg->AddEntry(gR, "#DeltaR alone", "lp"); lg->AddEntry(gJ, "#it{p}_{T}^{rel} #times CSVv2 + #DeltaR", "lp"); lg->Draw(); }
    pb->cd();
    TH1F *fr2 = gPad->DrawFrame(0., 0., 20., 450.); g.styleFrame(fr2, w, 1, 0.07);
    fr2->GetYaxis()->SetLabelSize(w == 0 ? 0.07 : 0.); fr2->GetXaxis()->SetLabelSize(0.07); fr2->GetYaxis()->SetNdivisions(505);
    TGraph *cs[3] = {cR, cM, cJ}; const char *hexB[3] = {okabeHex[1], okabeHex[6], okabeHex[3]}; /* DeltaR, MC tagger, sum */ const int mkB[3] = {markFilledDiamond, markFilledSquare, 34};
    for(int i = 0; i < 3; i++){ cs[i]->SetLineColor(TColor::GetColor(hexB[i])); cs[i]->SetMarkerColor(TColor::GetColor(hexB[i])); cs[i]->SetMarkerStyle(mkB[i]); cs[i]->SetMarkerSize(1.5); cs[i]->SetLineWidth(3); cs[i]->Draw("LP SAME"); }
    if(w == 0){ lg2 = makeLegend(0.22, 0.70, 0.99, 0.97, 0.058);
      lg2->AddEntry(cR, "#DeltaR alone", "lp"); lg2->AddEntry(cM, "#it{p}_{T}^{rel} #times CSVv2, PYTHIA tagger", "lp"); lg2->AddEntry(cJ, "sum of the two", "lp"); lg2->Draw(); }
  }
  cv->cd(); TLatex a; a.SetNDC(); a.SetTextFont(42); a.SetTextSize(0.040);
  a.SetTextAlign(31); a.DrawLatex(1. - rm, 0.012, "axis smearing #sigma (10^{-3})");
  a.SetTextAngle(90); a.DrawLatex(0.018, 1. - tm, "fitted b fraction"); a.DrawLatex(0.018, yS - 0.01, "#Delta#chi^{2} from its minimum");
  g.cmsLabel(cv, "Internal", "pp (5.02 TeV), #it{p}_{T}^{rel} 0-5 GeV, 4 CSVv2 categories", 1.2);
  const TString out = Form("%s/figures/bPurity/PFJets_pp/csvV2_2D/dRaxisProfile_fit5.pdf", repo);
  savePdfTight(cv, out);
  printf("\nfigure %s\n", out.Data());
}
