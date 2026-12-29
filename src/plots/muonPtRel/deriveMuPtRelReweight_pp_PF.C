// deriveMuPtRelReweight_pp_PF.C  (2026-12-29)
//
// Weight that makes the PYTHIA muon pTrel spectrum of the muon-tagged PF jets agree with the pp data, as one smooth
// function of (muon pTrel, reco jet pT), for the PYTHIA template scan (PYTHIA_scan.C, config_PYTHIA.h: doPtRelReweightToData).
//
// Inputs: the pp SingleMuon and PYTHIA DiJet scans of 2026-11-19 / 2026-11-17 (same selection: mu12, tight, 15-999 GeV,
// jetTrkMax and W-decay filters), all-flavor map h_muptrel_recoJetPt_inclRecoMuonTag_triggerOn (muon pTrel x jet pT).
//
// Model:  ln w = sum_{i = 0..nX} sum_{j = 0..nY} p_ij u^i L^j,  u = min(pTrel, 4 GeV),  L = ln(pT / 100 GeV), pT clamped to
// [50, 300] GeV (data start at 50 GeV; 300-500 GeV is one thin window). Fitted by folding: in every jet-pT window data and
// PYTHIA are normalized to unit area, PYTHIA is weighted cell by cell (0.1 GeV x 5 GeV), normalized again and compared with
// the data in pTrel bins, chi2 with data (+) weighted PYTHIA errors, the latter frozen at the previous of 4 passes (PYTHIA
// statistics dominate, and errors that scale with the fitted weight pull it up). Only the pTrel SHAPE enters, so the p_0j (a factor that
// depends on jet pT alone) are not fitted but set afterwards by requiring that the weight keeps PYTHIA's yield in every
// window (least squares over the windows; the residual change of each yield is printed). The order (nX, nY) with the smallest AIC = chi2 + 2 npar
// among nX = 1..4, nY = 0..2 is written.
//
// NOTE: the weight is the same for every flavor. PYTHIA at its own flavor fractions then reproduces the data by
// construction, so a pTrel purity fit with reweighted templates is pulled to PYTHIA's (reweighted) b fraction. Closure
// checks here use the sample the weight was derived from.
//
// Usage, from src/plots/muonPtRel/:   root -l -b -q 'deriveMuPtRelReweight_pp_PF.C'         // fit, figure
//                                     root -l -b -q 'deriveMuPtRelReweight_pp_PF.C(true)'   // also writes the header
// Writes headers/fitParameters/muPtRelReweight_PYTHIA_PF.h, figures/muonPtRel/reweight/muPtRelReweight_pp_PF.pdf
#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TLine.h"
#include "TDatime.h"
#include "TF1.h"
#include "TMatrixD.h"
#include "TVectorD.h"
#include "TDecompSVD.h"
#include "Math/Minimizer.h"
#include "Math/Factory.h"
#include "Math/Functor.h"
#include <vector>
#include "../../../headers/plotting/plotStyle.h"
#include "../../../headers/plotting/gridPads.h"

namespace prw {
const TString repo = "/home/clayton/Analysis/code/bJetRaaAnalysis/";
const TString fPP = "pp_SingleMuon_manualJEC_mu12_pTmu-15to999_tight_deltaR-40_mu12TriggerEfficiencyCorrection_jetTrkMaxFilter_WDecayFilter_2026-11-19.root";
const TString fPY = "PYTHIA_DiJet_manualJEC_pThat-15_mu12_pTmu-15to999_tight_vzReweight_jetTrkMaxFilter_removeHYDJETjet0p35CutOnGen_WDecayFilter_axisSmearScan_genMuTagFix_2026-11-17.root";
const char *hn = "h_muptrel_recoJetPt_inclRecoMuonTag_triggerOn";
const double uMax = 4., ptLo = 50., ptHi = 300.;
// fit windows (on the maps' 5 GeV grid) and pTrel bins (0.1 GeV grid, 0-10 GeV)
const std::vector<double> win = {50, 60, 70, 80, 90, 100, 110, 120, 135, 150, 175, 200, 250, 300, 500};
const std::vector<double> xb = {0, .2, .4, .6, .8, 1., 1.2, 1.4, 1.6, 1.8, 2., 2.3, 2.6, 3., 3.5, 4., 5., 10.};

struct Cell { double x, pt, m, e2; };
struct Win { std::vector<std::vector<Cell>> c; std::vector<double> d, ed; double nEffMC; };
std::vector<Win> W;

double lnw(const double *p, int nX, int nY, double x, double pt)
{
  const double u = TMath::Min(uMax, TMath::Max(0., x)), L = log(TMath::Min(ptHi, TMath::Max(ptLo, pt))/100.);
  double s = 0., ui = 1.;
  for(int i = 0; i <= nX; i++){ double lj = 1.; for(int j = 0; j <= nY; j++){ s += p[i*(nY + 1) + j]*ui*lj; lj *= L; } ui *= u; }
  return s;
}

void build(TH2D *D, TH2D *M, const std::vector<double> &edges, std::vector<Win> &out)
{
  out.clear();
  const int nx = xb.size() - 1;
  for(size_t w = 0; w + 1 < edges.size(); w++){
    const int y1 = D->GetYaxis()->FindBin(edges[w] + 1e-6), y2 = D->GetYaxis()->FindBin(edges[w + 1] - 1e-6);
    Win q; q.c.resize(nx); q.d.assign(nx, 0.); q.ed.assign(nx, 0.);
    double sd = 0., sm = 0., sm2 = 0.;
    for(int b = 0; b < nx; b++){
      const int x1 = D->GetXaxis()->FindBin(xb[b] + 1e-6), x2 = D->GetXaxis()->FindBin(xb[b + 1] - 1e-6);
      for(int ix = x1; ix <= x2; ix++) for(int iy = y1; iy <= y2; iy++){
        q.d[b] += D->GetBinContent(ix, iy); q.ed[b] += pow(D->GetBinError(ix, iy), 2);
        const double m = M->GetBinContent(ix, iy), e = M->GetBinError(ix, iy);
        if(m > 0.) q.c[b].push_back({M->GetXaxis()->GetBinCenter(ix), M->GetYaxis()->GetBinCenter(iy), m, e*e});
        sm += m; sm2 += e*e;
      }
      sd += q.d[b];
    }
    for(int b = 0; b < nx; b++){ q.d[b] /= sd; q.ed[b] = sqrt(q.ed[b])/sd; for(auto &c : q.c[b]){ c.m /= sm; c.e2 /= sm*sm; } }
    q.nEffMC = sm*sm/sm2; out.push_back(q);
  }
}

// weighted PYTHIA content and error of one bin; p == nullptr = unweighted
void fold(const std::vector<Cell> &c, const double *p, int nX, int nY, double &m, double &e)
{
  m = 0.; e = 0.;
  for(const auto &q : c){ const double w = p ? exp(lnw(p, nX, nY, q.x, q.pt)) : 1.; m += w*q.m; e += w*w*q.e2; }
  e = sqrt(e);
}
// PYTHIA yield of a window after / before the weight
double yield(const Win &q, const double *p, int nX, int nY)
{
  double y = 0.; for(const auto &b : q.c) for(const auto &c : b) y += c.m*exp(lnw(p, nX, nY, c.x, c.pt));
  return y;
}
// p_0j from yield conservation: ln y(window) = -sum_j p_0j L^j, iterated because L varies inside a window
void setNorm(const std::vector<Win> &V, double *p, int nX, int nY)
{
  for(int it = 0; it < 5; it++){
    TMatrixD A(nY + 1, nY + 1); TVectorD b(nY + 1);
    for(const auto &q : V){
      double L = 0.; for(const auto &bin : q.c) for(const auto &c : bin) L += c.m*log(TMath::Min(ptHi, c.pt)/100.);
      const double ly = log(yield(q, p, nX, nY));
      for(int i = 0; i <= nY; i++){ b[i] -= ly*pow(L, i); for(int j = 0; j <= nY; j++) A(i, j) += pow(L, i + j); }
    }
    TDecompSVD d(A); bool ok; const TVectorD x = d.Solve(b, ok);
    for(int j = 0; j <= nY; j++) p[j] += x[j];
  }
}
double chi2(const std::vector<Win> &V, const double *p, int nX, int nY, int *n = nullptr, int only = -1, const double *pErr = nullptr)
{
  double s = 0.; int k = 0;
  for(size_t w = 0; w < V.size(); w++){
    if(only >= 0 && (int) w != only) continue;
    const double y = p ? yield(V[w], p, nX, nY) : 1., yE = pErr ? yield(V[w], pErr, nX, nY) : y;
    for(size_t b = 0; b < V[w].d.size(); b++){
      double m, e; fold(V[w].c[b], p, nX, nY, m, e); m /= y;
      if(pErr){ double mE; fold(V[w].c[b], pErr, nX, nY, mE, e); }   // PYTHIA error frozen at pErr
      e /= yE;
      if(V[w].d[b] <= 0. || m <= 0.) continue;
      s += pow(V[w].d[b] - m, 2)/(pow(V[w].ed[b], 2) + e*e); k++;
    }
  }
  if(n) *n = k;
  return s;
}
}

void deriveMuPtRelReweight_pp_PF(bool writeHeader = false)
{
  using namespace prw;
  initPlotStyle(); TH1::AddDirectory(false);
  TFile *fD = TFile::Open(repo + "rootFiles/scanningOuput/pp/" + fPP), *fM = TFile::Open(repo + "rootFiles/scanningOuput/PYTHIA/" + fPY);
  TH2D *D = nullptr, *M = nullptr; fD->GetObject(hn, D); fM->GetObject(Form("%s_allJets_T0", hn), M);
  if(!D || !M || D->GetNbinsX() != M->GetNbinsX() || D->GetNbinsY() != M->GetNbinsY()){ printf("ERROR: input maps missing or binned differently\n"); return; }
  build(D, M, win, W);

  int nPts = 0; const double c0 = chi2(W, nullptr, 0, 0, &nPts);
  printf("\nunweighted: chi2 %.1f / %d bins\n  nX nY npar   chi2    AIC\n", c0, nPts);
  double best = 1e30; int bX = 0, bY = 0; std::vector<double> P, E;
  for(int nX = 1; nX <= 4; nX++) for(int nY = 0; nY <= 2; nY++){
    const int np = (nX + 1)*(nY + 1), nf = nX*(nY + 1);   // p_0j are fixed in the fit
    std::unique_ptr<ROOT::Math::Minimizer> mn(ROOT::Math::Factory::CreateMinimizer("Minuit2", "Migrad"));
    std::vector<double> q(np, 0.);   // PYTHIA errors frozen at the previous pass
    ROOT::Math::Functor f([&](const double *p){ return chi2(W, p, nX, nY, nullptr, -1, q.data()); }, np);
    mn->SetFunction(f); mn->SetMaxFunctionCalls(200000); mn->SetTolerance(0.01); mn->SetStrategy(2); mn->SetPrintLevel(0);
    for(int k = 0; k < np; k++){ if(k <= nY) mn->SetFixedVariable(k, Form("p%d", k), 0.); else mn->SetVariable(k, Form("p%d", k), 0., 0.02); }
    bool ok = false; for(int it = 0; it < 4; it++){ ok = mn->Minimize(); q.assign(mn->X(), mn->X() + np); } const double aic = mn->MinValue() + 2.*nf;
    printf("  %d  %d  %3d  %7.1f %7.1f%s\n", nX, nY, nf, mn->MinValue(), aic, ok ? "" : "   (Migrad not converged)");
    if(ok && aic < best){ best = aic; bX = nX; bY = nY; P.assign(mn->X(), mn->X() + np); E.assign(mn->Errors(), mn->Errors() + np); }
  }
  setNorm(W, P.data(), bX, bY); const double *p = P.data();
  printf("chosen: nX = %d, nY = %d\n", bX, bY);
  for(int i = 0; i <= bX; i++) for(int j = 0; j <= bY; j++) printf("  p%d%d = %+.5f +- %.5f\n", i, j, P[i*(bY + 1) + j], E[i*(bY + 1) + j]);   // p_0j: from the yields, no error

  printf("\n window     N_eff(MC)  chi2 before  after / bins   yield after / before   <pTrel> data  PYTHIA  weighted\n");
  for(size_t w = 0; w < W.size(); w++){
    int n; const double a = chi2(W, nullptr, 0, 0, nullptr, w), b = chi2(W, p, bX, bY, &n, w);
    double y = 0., m1 = 0., m0 = 0.;
    for(auto &bin : W[w].c) for(auto &c : bin){ const double ww = exp(lnw(p, bX, bY, c.x, c.pt)); y += ww*c.m; m1 += ww*c.m*c.x; m0 += c.m*c.x; }
    TH1D *h = D->ProjectionX("tmp", D->GetYaxis()->FindBin(win[w] + 1e-6), D->GetYaxis()->FindBin(win[w + 1] - 1e-6));
    printf(" %3.0f-%3.0f   %8.0f   %8.1f  %8.1f / %d       %.4f               %.3f       %.3f   %.3f\n", win[w], win[w + 1], W[w].nEffMC, a, b, n, y, h->GetMean(), m0, m1/y); delete h;
  }
  for(int iy = 1; iy < M->GetYaxis()->FindBin(50. + 1e-6); iy += 2){   // below the data: weight at 50 GeV on a softer spectrum
    double a = 0., b = 0.; for(int k = iy; k < iy + 2; k++) for(int ix = 1; ix <= M->GetNbinsX(); ix++){ const double m = M->GetBinContent(ix, k); a += m; b += m*exp(lnw(p, bX, bY, M->GetXaxis()->GetBinCenter(ix), M->GetYaxis()->GetBinCenter(k))); }
    if(a > 0.) printf(" %3.0f-%3.0f   (no data, extrapolated)                       %.4f\n", M->GetYaxis()->GetBinLowEdge(iy), M->GetYaxis()->GetBinUpEdge(iy + 1), b/a);
  }
  double lo = 1e9, hi = 0.; for(double x = 0.; x <= 10.; x += 0.05) for(double pt = 20.; pt <= 500.; pt += 5.){ const double v = exp(lnw(p, bX, bY, x, pt)); lo = TMath::Min(lo, v); hi = TMath::Max(hi, v); }
  printf("weight range over pTrel 0-10 GeV, jet pT 20-500 GeV: %.3f - %.3f\n", lo, hi);

  // what the weight does to PYTHIA's own b fraction (the same weight for every flavor)
  TH2D *B = nullptr, *G = nullptr; fM->GetObject(Form("%s_bJets_T0", hn), B); fM->GetObject(Form("%s_bGSJets_T0", hn), G);
  if(B && G){
    printf("\n PYTHIA b fraction of the muon-tagged jets, before -> after\n");
    for(size_t w = 0; w + 1 < win.size(); w++){
      double s[2][2] = {{0.}};
      for(int ix = 1; ix <= M->GetNbinsX(); ix++) for(int iy = M->GetYaxis()->FindBin(win[w] + 1e-6); iy <= M->GetYaxis()->FindBin(win[w + 1] - 1e-6); iy++){
        const double ww = exp(lnw(p, bX, bY, M->GetXaxis()->GetBinCenter(ix), M->GetYaxis()->GetBinCenter(iy))), b = B->GetBinContent(ix, iy) + G->GetBinContent(ix, iy), a = M->GetBinContent(ix, iy);
        s[0][0] += b; s[0][1] += a; s[1][0] += ww*b; s[1][1] += ww*a;
      }
      printf("  %3.0f-%3.0f  %.3f -> %.3f\n", win[w], win[w + 1], s[0][0]/s[0][1], s[1][0]/s[1][1]);
    }
  } else printf("b maps not found, b fraction not printed\n");

  if(writeHeader){
    const TString out = repo + "headers/fitParameters/muPtRelReweight_PYTHIA_PF.h"; FILE *o = fopen(out, "w"); TDatime t;
    fprintf(o, "#pragma once\n// Weight of the muon-tagged PF jets of PYTHIA_scan.C that makes their muon pTrel spectrum agree with the pp data\n"
               "// (config_PYTHIA.h: doPtRelReweightToData).\n"
               "// GENERATED by src/plots/muonPtRel/deriveMuPtRelReweight_pp_PF.C(true) on %d-%d-%d -- do not edit by hand, rerun the macro.\n//\n", t.GetYear(), t.GetMonth(), t.GetDay());
    fprintf(o, "// ln w = sum_ij p_ij u^i L^j,  u = min(pTrel, %.0f GeV),  L = ln(pT / 100 GeV), reco jet pT clamped to [%.0f, %.0f] GeV.\n"
               "// Shape only: the yield of every jet-pT window is kept. Same weight for every flavor.\n"
               "// Valid for mu12, tight, muon pT 15-999 GeV, plain PF jets (manual JEC), W-decay and jetTrkMax filters.\n"
               "// chi2 over 50-500 GeV: %.1f before, %.1f after, %d bins, %d shape parameters.\n// data:   %s\n// PYTHIA: %s\n", uMax, ptLo, ptHi, c0, chi2(W, p, bX, bY), nPts, bX*(bY + 1), fPP.Data(), fPY.Data());
    fprintf(o, "#include <cmath>\n#include <algorithm>\nconst int muPtRelRW_nX = %d, muPtRelRW_nY = %d;\nconst double muPtRelRW_p[muPtRelRW_nX + 1][muPtRelRW_nY + 1] = {\n", bX, bY);
    for(int i = 0; i <= bX; i++){ fprintf(o, "  {"); for(int j = 0; j <= bY; j++) fprintf(o, "%s%.8f", j ? ", " : "", P[i*(bY + 1) + j]); fprintf(o, "}%s\n", i < bX ? "," : "\n};"); }
    fprintf(o, "const double muPtRelRW_uMax = %.1f, muPtRelRW_ptLo = %.1f, muPtRelRW_ptHi = %.1f;\n"
               "inline double muPtRelReweightPP(double ptRel, double jetPt){\n"
               "  if(!(ptRel >= 0.) || !(jetPt > 0.)) return 1.;\n"
               "  const double u = std::min(muPtRelRW_uMax, ptRel), L = std::log(std::min(muPtRelRW_ptHi, std::max(muPtRelRW_ptLo, jetPt))/100.);\n"
               "  double s = 0., ui = 1.;\n"
               "  for(int i = 0; i <= muPtRelRW_nX; i++){ double lj = 1.; for(int j = 0; j <= muPtRelRW_nY; j++){ s += muPtRelRW_p[i][j]*ui*lj; lj *= L; } ui *= u; }\n"
               "  return std::exp(s);\n}\n", uMax, ptLo, ptHi);
    fclose(o); printf("wrote %s\n", out.Data());
  }

  // figure: unit-area spectra over data / PYTHIA, five windows; ratio before (open) and after (filled) the weight
  const std::vector<double> dw = {60, 80, 100, 150, 200, 300}; std::vector<Win> V; build(D, M, dw, V);
  const int nw = dw.size() - 1, nx = xb.size() - 1;
  TCanvas *cv = new TCanvas("cv", "", 2000, 900); GridPads g = makeGridPads(cv, nw, 2, 0.055, 0.01, 0.11, 0.075);
  for(int w = 0; w < nw; w++){
    TH1D *hd = new TH1D(Form("hd%d", w), "", nx, xb.data()), *hm = (TH1D*) hd->Clone(Form("hm%d", w)), *hw = (TH1D*) hd->Clone(Form("hw%d", w)), *r0 = (TH1D*) hd->Clone(Form("r0%d", w)), *r1 = (TH1D*) hd->Clone(Form("r1%d", w));
    for(int b = 0; b < nx; b++){
      const double bw = xb[b + 1] - xb[b], d = V[w].d[b], ed = V[w].ed[b]; double m, e, mw, ew;
      fold(V[w].c[b], nullptr, 0, 0, m, e); fold(V[w].c[b], p, bX, bY, mw, ew);
      hd->SetBinContent(b + 1, d/bw); hd->SetBinError(b + 1, ed/bw); hm->SetBinContent(b + 1, m/bw); hm->SetBinError(b + 1, e/bw); hw->SetBinContent(b + 1, mw/bw); hw->SetBinError(b + 1, ew/bw);
      if(d > 0. && m > 0.){ r0->SetBinContent(b + 1, d/m); r0->SetBinError(b + 1, d/m*hypot(ed/d, e/m)); r1->SetBinContent(b + 1, d/mw); r1->SetBinError(b + 1, d/mw*hypot(ed/d, ew/mw)); }
    }
    styleH(hd, hexData, markFilledCircle, 1.5); styleLine(hm, hexMC, 4); styleLine(hw, hexCorrected, 4); hw->SetLineStyle(2);
    styleH(r0, hexMC, markOpenSquare, 1.5); styleH(r1, hexCorrected, markFilledCircle, 1.5);
    g.at(w, 0)->cd(); TH1F *fr = gPad->DrawFrame(0., 0., 4.99, 1.05); g.styleFrame(fr, w, 0, 0.06);
    hm->Draw("hist same"); hw->Draw("hist same"); hd->Draw("e same");
    g.text(w, 0, 0.09, Form("%.0f < #it{p}_{T}^{jet} < %.0f GeV", dw[w], dw[w + 1]), 0.058);
    if(w == 0){ TLegend *l = makeLegend(0.52, 0.50, 0.97, 0.76, 0.062); l->AddEntry(hd, "pp data", "p"); l->AddEntry(hm, "PYTHIA", "l"); l->AddEntry(hw, "reweighted", "l"); l->Draw(); }
    g.at(w, 1)->cd(); TH1F *f2 = gPad->DrawFrame(0., 0.55, 4.99, 1.55); g.styleFrame(f2, w, 1, 0.055);
    TLine *one = new TLine(0., 1., 4.99, 1.); one->SetLineStyle(2); one->Draw();
    const double pm = sqrt(dw[w]*dw[w + 1]); TF1 *fw = new TF1(Form("fw%d", w), [=](double *x, double *){ return exp(lnw(P.data(), bX, bY, x[0], pm)); }, 0., 4.99, 0);
    fw->SetNpx(500); fw->SetLineWidth(4); fw->SetLineColor(TColor::GetColor(hexMC)); fw->Draw("same");
    r0->Draw("e same"); r1->Draw("e same");
    if(w == 0){ TLegend *l = makeLegend(0.30, 0.77, 0.97, 0.97, 0.050); l->AddEntry(r0, "data / PYTHIA", "p"); l->AddEntry(fw, "weight", "l"); l->AddEntry(r1, "data / reweighted", "p"); l->Draw(); }
  }
  g.titles(cv, "muon #it{p}_{T}^{rel} (GeV)", "", 0.045);
  TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.040); t.SetTextAngle(90); t.SetTextAlign(21); t.DrawLatex(0.018, 0.72, "1/#it{N} d#it{N}/d#it{p}_{T}^{rel} (GeV^{-1})"); t.DrawLatex(0.018, 0.31, "ratio");
  g.cmsLabel(cv, "Internal", "pp, #sqrt{#it{s}} = 5.02 TeV", 1.);
  const TString dir = repo + "figures/muonPtRel/reweight/"; gSystem->mkdir(dir, true); savePdfTight(cv, dir + "muPtRelReweight_pp_PF.pdf");
}
