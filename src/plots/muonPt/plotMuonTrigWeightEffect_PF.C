// plotMuonTrigWeightEffect_PF.C  (2026-12-06)
//
// Effect of the HLT_HIL3Mu12 single-muon trigger-efficiency weight 1/f_HLT(pT^mu) (AN Section 6.4)
// on the tagging muon of the muon-tagged jets in data, pp and the four PbPb classes:
//   muon pT   (type 0)   and   muon pTrel (type 1),
// each as weighted (the analysis) and unweighted, as yields per GeV (dN/dx, not unit area),
// with weighted / unweighted below. Rows = the fit windows 80-100, 100-120, 120-150, 150-200, 200-300 GeV.
//
// The 2026-11-19 SingleMuon scans fill ONLY the weighted maps (w_trig = w / f_HLT(pT^mu), the scans'
// own fit functions of HLTFitParams_pp.h / HLTFitParams_PbPb_MinBias.h, PbPb per class). The unweighted
// maps are recovered offline by multiplying each muon-pT bin back by f_HLT:
//   muon pT   bin by bin of the 1 GeV map h_mupt_recoJetPt_inclRecoMuonTag_triggerOn
//   muon pTrel from h_muptrel_mupt_recoJetPt_inclRecoMuonTag_triggerOn (0.1 GeV x 20 muon-pT bins x
//             jet pT), each muon-pT bin of the window scaled by <f_HLT> of that bin, the weighted
//             average of f_HLT over its 1 GeV bins in the SAME jet-pT window (ptRel taken independent
//             of the muon pT inside a bin; above 100 GeV f_HLT at the bin centre)
// Same events, so the ratio panels carry no error bars.
//
// Usage, from src/plots/muonPt/:
//   root -l -b -q 'plotMuonTrigWeightEffect_PF.C(0)'            // grid, muon pT
//   root -l -b -q 'plotMuonTrigWeightEffect_PF.C(1)'            // grid, muon pTrel
//   root -l -b -q 'plotMuonTrigWeightEffect_PF.C(2, 1, 1)'      // one system, one window, both observables
//        (system 0 = pp, 1-4 = PbPb 50-80 ... 0-10%; window index 0-4; the figure of Section 6.4)
// Writes figures/muPt/trigWeight/trigWeight_{muonPt,muonPtRel}_grid.pdf, trigWeight_single_<sys>_<win>.pdf

#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TH3D.h"
#include "TF1.h"
#include "TCanvas.h"
#include "TPad.h"
#include "TLine.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TSystem.h"
#include "../../../headers/plotting/plotStyle.h"
#include "../../../headers/fitParameters/HLTFitParams_pp.h"
#include "../../../headers/fitParameters/HLTFitParams_PbPb_MinBias.h"

namespace tw {

const TString repo = "/home/clayton/Analysis/code/bJetRaaAnalysis/";
const TString fPP = repo + "rootFiles/scanningOuput/pp/pp_SingleMuon_manualJEC_mu12_pTmu-15to999_tight_deltaR-40_mu12TriggerEfficiencyCorrection_jetTrkMaxFilter_WDecayFilter_2026-11-19.root";
const TString fAA = repo + "rootFiles/scanningOuput/PbPb/PbPb_SingleMuon_manualJEC_mu12_pTmu-15to999_tight_mu12TriggerEfficiencyCorrection_jetTrkMaxFilter_WDecayFilter_2026-11-19_ultraFineCentBins.root";
const char *mu2 = "h_mupt_recoJetPt_inclRecoMuonTag_triggerOn";
const char *pr3 = "h_muptrel_mupt_recoJetPt_inclRecoMuonTag_triggerOn";

const int nWin = 5;
const double wLo[nWin] = { 80., 100., 120., 150., 200.};
const double wHi[nWin] = {100., 120., 150., 200., 300.};
const int nSys = 5;
const char *sysLab[nSys] = {"pp", "PbPb 50-80%", "PbPb 30-50%", "PbPb 10-30%", "PbPb 0-10%"};
const char *sysTag[nSys] = {"pp", "C4", "C3", "C2", "C1"};
// ultraFine slices of each coarse class (index 1-4 = 0-10 ... 50-80%)
const int sLo[5] = {0, 1, 3, 7, 11}, sHi[5] = {0, 2, 6, 10, 16};

TF1 *F[5];   // F[0] pp, F[1..4] PbPb class 1 (0-10%) ... 4 (50-80%)
void loadF()
{
  const char *fm = "[0] - ([0] - [1])*exp(-[2]*x)";
  double p[5][3] = {{HLTFitParam_0, HLTFitParam_1, HLTFitParam_2}, {HLTFitParam_C1_0, HLTFitParam_C1_1, HLTFitParam_C1_2},
                    {HLTFitParam_C2_0, HLTFitParam_C2_1, HLTFitParam_C2_2}, {HLTFitParam_C3_0, HLTFitParam_C3_1, HLTFitParam_C3_2},
                    {HLTFitParam_C4_0, HLTFitParam_C4_1, HLTFitParam_C4_2}};
  for(int i = 0; i < 5; i++){ F[i] = new TF1(Form("fHLT%d", i), fm, 0., 500.); F[i]->SetParameters(p[i]); }
}
// plot column (0 = pp, 1..4 = 50-80 ... 0-10%) -> index into F and the class index of the scan
int fIdx(int col){ return col == 0 ? 0 : 5 - col; }

struct Sys { TH2D *m2 = nullptr; TH3D *m3 = nullptr; TF1 *f = nullptr; };

Sys load(TFile *fp, TFile *fa, int col)
{
  Sys S; S.f = F[fIdx(col)];
  if(col == 0){ S.m2 = (TH2D*) fp->Get(mu2)->Clone(Form("m2_%d", col)); S.m3 = (TH3D*) fp->Get(pr3)->Clone(Form("m3_%d", col)); }
  else {
    const int ci = 5 - col;
    for(int s = sLo[ci]; s <= sHi[ci]; s++){
      TH2D *a = (TH2D*) fa->Get(Form("%s_C%d", mu2, s)); TH3D *b = (TH3D*) fa->Get(Form("%s_C%d", pr3, s));
      if(!a || !b){ printf("ERROR: slice %d missing\n", s); return Sys(); }
      if(!S.m2){ S.m2 = (TH2D*) a->Clone(Form("m2_%d", col)); S.m3 = (TH3D*) b->Clone(Form("m3_%d", col)); }
      else { S.m2->Add(a); S.m3->Add(b); }
    }
  }
  S.m2->SetDirectory(nullptr); S.m3->SetDirectory(nullptr);
  return S;
}

struct Pair { TH1D *w, *u; double yieldRatio; };   // weighted, unweighted (counts), <1/f>

// muon pT of one window, 1 GeV bins 15-100
Pair muPt(const Sys &S, int iw)
{
  const int b1 = S.m2->GetYaxis()->FindBin(wLo[iw] + 1e-6), b2 = S.m2->GetYaxis()->FindBin(wHi[iw] - 1e-6);
  TH1D *w = S.m2->ProjectionX(Form("mw_%s_%d", S.m2->GetName(), iw), b1, b2, "e"); w->SetDirectory(nullptr);
  TH1D *u = (TH1D*) w->Clone(Form("mu_%s_%d", S.m2->GetName(), iw)); u->SetDirectory(nullptr);
  for(int i = 1; i <= u->GetNbinsX(); i++){
    const double f = S.f->Eval(u->GetBinCenter(i));
    u->SetBinContent(i, w->GetBinContent(i)*f); u->SetBinError(i, w->GetBinError(i)*f);
  }
  Pair P{w, u, w->Integral(w->FindBin(15.+1e-6), w->FindBin(100.-1e-6))/u->Integral(u->FindBin(15.+1e-6), u->FindBin(100.-1e-6))};
  return P;
}

// ptRel of one window, 0.1 GeV bins 0-5 (the map's native binning), muon pT > 15
Pair ptRel(const Sys &S, int iw)
{
  const TAxis *az = S.m3->GetZaxis(), *ay = S.m3->GetYaxis();
  const int z1 = az->FindBin(wLo[iw] + 1e-6), z2 = az->FindBin(wHi[iw] - 1e-6);
  // <f_HLT> per muon-pT bin of the 3D map from the 1 GeV spectrum of the same window
  const int b1 = S.m2->GetYaxis()->FindBin(wLo[iw] + 1e-6), b2 = S.m2->GetYaxis()->FindBin(wHi[iw] - 1e-6);
  TH1D *s = S.m2->ProjectionX(Form("sp_%s_%d", S.m2->GetName(), iw), b1, b2, "e");
  TH1D *w = nullptr, *u = nullptr;
  for(int k = 1; k <= S.m3->GetNbinsY(); k++){
    const double lo = ay->GetBinLowEdge(k), hi = ay->GetBinUpEdge(k);
    double num = 0., den = 0.;
    for(int j = s->FindBin(lo + 1e-6); j <= s->FindBin(hi - 1e-6) && j <= s->GetNbinsX(); j++){
      num += s->GetBinContent(j)*S.f->Eval(s->GetBinCenter(j)); den += s->GetBinContent(j);
    }
    const double fk = den > 0. ? num/den : S.f->Eval(0.5*(lo + hi));
    TH1D *pk = S.m3->ProjectionX(Form("pk_%s_%d_%d", S.m3->GetName(), iw, k), k, k, z1, z2, "e");
    if(!w){ w = (TH1D*) pk->Clone(Form("pw_%s_%d", S.m3->GetName(), iw)); w->Reset(); u = (TH1D*) w->Clone(Form("pu_%s_%d", S.m3->GetName(), iw)); w->SetDirectory(nullptr); u->SetDirectory(nullptr); }
    w->Add(pk);
    pk->Scale(fk); u->Add(pk);
    delete pk;
  }
  delete s;
  Pair P{w, u, w->Integral()/u->Integral()};
  return P;
}

} // namespace tw

// one panel pair (spectrum over ratio) of observable `type` for column `ix`, window `iw`, in pad coordinates
// returns false if empty. Draws into the two given pads.
static bool drawCell(int type, tw::Pair P, TPad *top, TPad *bot, bool L, bool B, double px, const char *label, const char *winLabel,
                     bool legend, double ratioLo, double ratioHi)
{
  const double xLo = type == 0 ? 15. : 0., xHi = type == 0 ? 100. : 5.;
  TH1D *hW, *hU;
  const double nW = P.w->Integral();
  if(type == 0){
    const double e[] = {15,17,19,21,23,25,28,31,34,37,40,45,50,55,60,65,70,75,80,85,90,100};
    hW = rebinTo(P.w, 21, e, Form("%s_r", P.w->GetName())); hU = rebinTo(P.u, 21, e, Form("%s_r", P.u->GetName()));
  } else {
    hW = (TH1D*) P.w->Rebin(2, Form("%s_r", P.w->GetName())); hU = (TH1D*) P.u->Rebin(2, Form("%s_r", P.u->GetName()));
  }
  const double iW = hW->Integral(), iU = hU->Integral();
  if(iW <= 0. || iU <= 0.) return false;
  hW->Scale(1., "width"); hU->Scale(1., "width");   // yields per GeV, NOT unit area: the ratio is the weight's effect on the yield
  TH1D *r = (TH1D*) hW->Clone(Form("%s_ratio", hW->GetName())); r->Divide(hU);
  for(int i = 1; i <= r->GetNbinsX(); i++) r->SetBinError(i, 0.);

  const int cW = TColor::GetColor(hexData), cU = TColor::GetColor(okabeHex[6]);
  // spectrum
  top->cd();
  double ymax = TMath::Max(hW->GetMaximum(), hU->GetMaximum())*1.25, ymin = 1e300;
  for(int i = 1; i <= hU->GetNbinsX(); i++){ const double v = TMath::Min(hW->GetBinContent(i), hU->GetBinContent(i)); if(v > 0. && v < ymin) ymin = v; }
  if(type == 0){ ymin = TMath::Max(ymin*0.2, 1e-30); ymax = ymax*TMath::Power(ymax/ymin, 0.45); }
  TH1F *fr = top->DrawFrame(xLo, type == 0 ? ymin : 0., xHi, ymax);
  for(TAxis *ax : {fr->GetXaxis(), fr->GetYaxis()}){ ax->SetTitle(""); ax->SetLabelFont(43); ax->SetLabelSize(px); ax->SetTickLength(0.03); }
  fr->GetXaxis()->SetNdivisions(505); fr->GetYaxis()->SetNdivisions(505);
  fr->GetXaxis()->SetLabelSize(0.);
  if(!L) fr->GetYaxis()->SetLabelSize(0.);
  hU->SetMarkerStyle(markOpenSquare); hU->SetMarkerSize(1.6); hU->SetMarkerColor(cU); hU->SetLineColor(cU); hU->SetLineWidth(2);
  hW->SetMarkerStyle(markFilledCircle); hW->SetMarkerSize(1.6); hW->SetMarkerColor(cW); hW->SetLineColor(cW); hW->SetLineWidth(2);
  hU->Draw("PE same"); hW->Draw("PE same");
  TLatex la; la.SetNDC(); la.SetTextFont(43); la.SetTextSize(px + 2);
  if(label) la.DrawLatex(top->GetLeftMargin() + 0.05, 1. - top->GetTopMargin() - 0.13, label);
  if(winLabel){
    if(type == 0) la.DrawLatex(top->GetLeftMargin() + 0.05, 1. - top->GetTopMargin() - 0.26, winLabel);
    else { la.SetTextAlign(31); la.DrawLatex(1. - top->GetRightMargin() - 0.04, 1. - top->GetTopMargin() - 0.13, winLabel); }
  }
  if(legend){
    TLegend *lg = new TLegend(type == 0 ? 0.30 : 0.50, type == 0 ? 0.08 : 0.36, type == 0 ? 0.80 : 0.95, type == 0 ? 0.30 : 0.58); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextFont(43); lg->SetTextSize(px);
    lg->AddEntry(hW, "Weighted", "pe"); lg->AddEntry(hU, "Unweighted", "pe"); lg->Draw();
  }
  top->RedrawAxis();
  // ratio
  bot->cd();
  TH1F *fb = bot->DrawFrame(xLo, ratioLo, xHi, ratioHi);
  for(TAxis *ax : {fb->GetXaxis(), fb->GetYaxis()}){ ax->SetTitle(""); ax->SetLabelFont(43); ax->SetLabelSize(px); ax->SetTickLength(0.03); }
  fb->GetXaxis()->SetNdivisions(505); fb->GetYaxis()->SetNdivisions(504);
  if(!L) fb->GetYaxis()->SetLabelSize(0.);
  if(!B) fb->GetXaxis()->SetLabelSize(0.);
  TLine *one = new TLine(xLo, 1., xHi, 1.); one->SetLineStyle(2); one->SetLineWidth(2); one->SetLineColor(kGray + 1); one->Draw();
  r->SetMarkerStyle(markFilledCircle); r->SetMarkerSize(1.6); r->SetMarkerColor(cW); r->SetLineColor(cW); r->SetLineWidth(2);
  r->Draw("P same");
  bot->RedrawAxis();
  (void) nW;
  return true;
}

// rotated y labels: one for the spectrum pad, a distinct two-line one for the ratio pad
static void yLabels(int type, double x, double yUp, double yLow, double size, double dx)
{
  TLatex t; t.SetNDC(); t.SetTextFont(43); t.SetTextSize(size); t.SetTextAngle(90); t.SetTextAlign(22);
  t.DrawLatex(x, yUp, type == 0 ? "d#it{N}/d#it{p}_{T}^{#mu} (GeV^{-1})" : "d#it{N}/d#it{p}_{T}^{rel} (GeV^{-1})");
  t.DrawLatex(x, yLow, "Ratio");
}

void plotMuonTrigWeightEffect_PF(int type = 0, int selSys = 4, int selWin = 1)
{
  using namespace tw;
  initPlotStyle();
  loadF();
  TFile *fp = TFile::Open(fPP), *fa = TFile::Open(fAA);
  if(!fp || !fa || fp->IsZombie() || fa->IsZombie()){ printf("ERROR: cannot open an input\n"); return; }
  std::vector<Sys> S; for(int c = 0; c < nSys; c++){ S.push_back(load(fp, fa, c)); if(!S.back().m2) return; }
  const TString outDir = repo + "figures/muPt/trigWeight/"; gSystem->mkdir(outDir, kTRUE);

  // printout: <1/f> and shape effect
  printf("weighted / unweighted yield (= <1/f_HLT>), and range of the unit-area ratio\n");
  for(int c = 0; c < nSys; c++) for(int iw = 0; iw < nWin; iw++){
    Pair a = muPt(S[c], iw), b = ptRel(S[c], iw);
    printf("  %-12s %3.0f-%3.0f GeV  yield ratio  muPt %.4f  ptRel %.4f   <ptRel> w %.4f u %.4f (%.2f%%)\n", sysLab[c], wLo[iw], wHi[iw],
           a.yieldRatio, b.yieldRatio, b.w->GetMean(), b.u->GetMean(), 100.*(b.w->GetMean()/b.u->GetMean() - 1.));
  }

  const double ratLo[2] = {0.95, 0.95}, ratHi[2] = {1.25, 1.25};
  const int px = 32;

  if(type <= 1){
    // ---- grid: 5 columns x 5 windows, spectrum + ratio per cell ----
    const double W = 2000., H = 2600.;
    const double lm = 0.095, rm = 0.008, tm = 0.035, bm = 0.040, fUp = 0.66;
    const double iwd = (1. - lm - rm)/nSys, bh = (1. - tm - bm)/nWin;
    TCanvas *cv = new TCanvas("cv_tw", "", W, H);
    for(int iw = 0; iw < nWin; iw++) for(int ix = 0; ix < nSys; ix++){
      Pair P = type == 0 ? muPt(S[ix], iw) : ptRel(S[ix], iw);
      const bool L = ix == 0, R = ix == nSys-1, T = iw == 0, B = iw == nWin-1;
      const double x1 = L ? 0. : lm + ix*iwd, x2 = R ? 1. : lm + (ix+1)*iwd;
      const double yTop = 1. - tm - iw*bh, ySplit = yTop - fUp*bh, yBot = yTop - bh, pw = x2 - x1;
      TPad *pads[2];
      for(int part = 0; part < 2; part++){
        const double y1 = part == 0 ? ySplit : (B ? 0. : yBot), y2 = part == 0 ? (T ? 1. : yTop) : ySplit, ph_ = y2 - y1;
        TPad *p = new TPad(Form("p_%d_%d_%d", iw, ix, part), "", x1, y1, x2, y2);
        p->SetLeftMargin(L ? lm/pw : 0.); p->SetRightMargin(R ? rm/pw : 0.);
        p->SetTopMargin(part == 0 && T ? tm/ph_ : 0.); p->SetBottomMargin(part == 1 && B ? bm/ph_ : 0.);
        p->SetFillStyle(0); p->SetFrameFillStyle(0);
        if(part == 0 && type == 0) p->SetLogy();
        cv->cd(); p->Draw(); pads[part] = p;
      }
      drawCell(type, P, pads[0], pads[1], L, B, px, T ? sysLab[ix] : nullptr, L ? Form("%.0f-%.0f GeV", wLo[iw], wHi[iw]) : nullptr,
               ix == 0 && iw == 0, ratLo[type], ratHi[type]);
    }
    cv->cd();
    TLatex t; t.SetNDC(); t.SetTextFont(43); t.SetTextSize(34);
    t.SetTextAlign(21); t.DrawLatex(lm + (1. - lm - rm)/2., 0.006, type == 0 ? "Muon #it{p}_{T} (GeV)" : "Muon #it{p}_{T}^{rel} (GeV)");
    for(int iw = 0; iw < nWin; iw++){
      const double yTop = 1. - tm - iw*bh, ySplit = yTop - fUp*bh, yBot = yTop - bh;
      yLabels(type, 0.014, 0.5*(yTop + ySplit) + (iw == 0 ? 0. : 0.), 0.5*(ySplit + yBot) + (iw == nWin-1 ? bm/2. : 0.), 28, 0.016);
    }
    t.SetTextAngle(0); t.SetTextAlign(11);
    t.SetTextFont(63); t.SetTextSize(44); t.DrawLatex(lm, 1. - tm + 0.008, "CMS");
    t.SetTextFont(53); t.SetTextSize(36); t.DrawLatex(lm + 0.060, 1. - tm + 0.008, "Internal");
    t.SetTextFont(43); t.SetTextSize(32); t.SetTextAlign(31);
    t.DrawLatex(1. - rm, 1. - tm + 0.008, "#it{p}_{T}^{#mu} > 15 GeV, |#it{#eta}^{#mu}| < 2.0, |#it{#eta}^{jet}| < 1.6     #sqrt{#it{s}_{NN}} = 5.02 TeV");
    savePdfTight(cv, outDir + (type == 0 ? "trigWeight_muonPt_grid.pdf" : "trigWeight_muonPtRel_grid.pdf"));
  } else {
    // ---- one system, one window: muon pT (left) and pTrel (right) ----
    const double W = 1500., H = 900.;
    const double lm = 0.095, rm = 0.012, tm = 0.075, bm = 0.115, fUp = 0.68;
    TCanvas *cv = new TCanvas("cv_tw1", "", W, H);
    const double lmi = 0.20, rmi = 0.03;                        // margins inside each of the two half-width pads (pad fractions)
    for(int ob = 0; ob < 2; ob++){
      Pair P = ob == 0 ? muPt(S[selSys], selWin) : ptRel(S[selSys], selWin);
      const double x1 = 0.5*ob, x2 = 0.5*(ob + 1), pw = x2 - x1;
      TPad *pads[2];
      for(int part = 0; part < 2; part++){
        const double ys = bm + (1. - tm - bm)*(1. - fUp);
        const double y1 = part == 0 ? ys : 0., y2 = part == 0 ? 1. : ys, ph_ = y2 - y1;
        TPad *p = new TPad(Form("q_%d_%d", ob, part), "", x1, y1, x2, y2);
        p->SetLeftMargin(lmi); p->SetRightMargin(rmi);
        p->SetTopMargin(part == 0 ? tm/ph_ : 0.); p->SetBottomMargin(part == 1 ? bm/ph_ : 0.);
        p->SetFillStyle(0); p->SetFrameFillStyle(0);
        if(part == 0 && ob == 0) p->SetLogy();
        cv->cd(); p->Draw(); pads[part] = p;
      }
      drawCell(ob, P, pads[0], pads[1], true, true, 30, ob == 0 ? sysLab[selSys] : nullptr, Form("%.0f-%.0f GeV", wLo[selWin], wHi[selWin]),
               ob == 0, ratLo[ob], ratHi[ob]);
      cv->cd(); TLatex t; t.SetNDC(); t.SetTextFont(43); t.SetTextSize(34); t.SetTextAlign(21);
      t.DrawLatex(x1 + pw*(lmi + (1. - rmi - lmi)*0.5), 0.012, ob == 0 ? "Muon #it{p}_{T} (GeV)" : "Muon #it{p}_{T}^{rel} (GeV)");
    }
    cv->cd();
    TLatex t; t.SetNDC(); t.SetTextFont(43);
    { const double ys = bm + (1. - tm - bm)*(1. - fUp);
      for(int ob = 0; ob < 2; ob++) yLabels(ob, 0.5*ob + 0.037, 0.5*(1. - tm + ys), 0.5*(ys + bm), 30, 0.028); }
    t.SetTextAngle(0); t.SetTextAlign(11);
    t.SetTextFont(63); t.SetTextSize(40); t.DrawLatex(0.10, 1. - tm + 0.015, "CMS");
    t.SetTextFont(53); t.SetTextSize(34); t.DrawLatex(0.168, 1. - tm + 0.015, "Internal");
    t.SetTextFont(43); t.SetTextSize(30); t.SetTextAlign(31);
    t.DrawLatex(1. - rm, 1. - tm + 0.015, "#sqrt{#it{s}_{NN}} = 5.02 TeV");
    savePdfTight(cv, outDir + Form("trigWeight_single_%s_%.0fto%.0f.pdf", sysTag[selSys], wLo[selWin], wHi[selWin]));
  }
}
