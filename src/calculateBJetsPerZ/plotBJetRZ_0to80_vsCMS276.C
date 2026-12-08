// b-jet R_Z in PbPb 0-80% (one class) against the CMS 2.76 TeV b-jet R_AA in
// 0-100% (PRL 113 (2014) 132301, HEPData ins1269454 Table 7; the values in
// headers/publishedData/CMS_bJetRAA_2p76TeV_PRL113.h). Created 2026-10-12 (user).
//
// 0-80% from the four coarse classes of the chain, with no new chain run:
// the b jets per Z of a class is S_c = N_b,c / N_Z,c, so the 0-80% value is
//   S = sum_c N_b,c / sum_c N_Z,c = sum_c w_c S_c,   w_c = N_Z,c / sum N_Z
// and R_Z(0-80%) = S / S_pp = sum_c w_c R_Z^c: the N_Z-weighted mean of the
// class ratios, exact for the nominal values (every correction is per class;
// the unfolding of the sum would differ from the sum of the unfoldings only
// slightly). N_Z,c is counted here from the chain's Z-count file
// (calculateJetsPerZ.cc: h_dimuonMass_C<slice> summed over the class's
// ultraFine slices, 60-120 GeV, no same-sign subtraction, as the chain), and
// agrees with the chain's N_Z stat. source (1/rel^2) to the unit.
// Uncertainties, approximate: stat = quadrature sum of w_c x class stat (the
// common pp stat is counted per class, a slight underestimate); syst = linear
// sum of w_c x class total syst (fully correlated across classes, conservative).
// A proper 0-80% needs the chain run on the merged class (purity fit, fakes,
// response, efficiencies on the 0-80% histograms), not done here.
//
// Not like for like: 5.02 vs 2.76 TeV; N_Z vs <T_AA> normalization; 0-80 vs
// 0-100%; PF R = 0.4, |eta| < 1.6, muon tag vs calo R = 0.3, |eta| < 2,
// secondary-vertex tag. The CMS global 3.6% (pp) (+) 5.7% (T_AA) is the box at
// unity at the right edge.
//
// inputs  rootFiles/systematics/bJetsPerZSys_PF_MBcaloMatched_JEUppCorr_<variant>.root
//           h_nom_b_PbPbOverPP_C<n>, h_statRel_b_PbPbOverPP_C<n>, h_sysRel_total_b_PbPbOverPP_C<n>
//         the PbPb Z-count file (zCountFilePbPb of calculateJetsPerZ.cc)
// Usage, from src/calculateBJetsPerZ/:
//   root -l -b -q plotBJetRZ_0to80_vsCMS276.C
// Output: figures/fullChain_PF_MBcaloMatched/12_reverseUnfold/bJetRZ_0to80_vsCMS276_PF_MBcaloMatched_JEUppCorr_reverseUnfold.pdf

#include "TFile.h"
#include "TH1D.h"
#include "TH1F.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TLine.h"
#include "TBox.h"
#include "TGraphErrors.h"
#include "TMath.h"
#include "../../headers/plotting/plotStyle.h"
#include "../../headers/plotting/coarseCent.h"
#include "../../headers/publishedData/CMS_bJetRAA_2p76TeV_PRL113.h"

const char *zFilePbPb080 = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/PbPb/PbPb_SingleMuon_manualJEC_mu12_pTmu-15to999_tight_jetTrkMaxFilter_WDecayFilter_2026-9-24_ultraFineCentBins.root";
const double zLo080 = 60., zHi080 = 120.;   // calculateJetsPerZ.cc zMassLo / zMassHi, subtractSameSignBkg = false

void plotBJetRZ_0to80_vsCMS276(const char *variant = "reverseUnfold"){
  if(TString(variant) == "bayes") variant = "";
  initPlotStyle();
  const bool rev = TString(variant) == "reverseUnfold" || TString(variant) == "genFit";
  if(TString(variant) != "" && !rev){ printf("ERROR: variant is \"\", bayes, reverseUnfold or genFit\n"); return; }
  const TString inPath = rev ? TString(Form("../../rootFiles/systematics/bJetsPerZSys_PF_MBcaloMatched_JEUppCorr_%s.root", variant)) : TString("../../rootFiles/systematics/bJetsPerZSys_PF_MBcaloMatched_JEUppCorr.root");
  const char *oDir = rev ? (TString(variant) == "genFit" ? "../../figures/fullChain_PF_MBcaloMatched/13_genFit/" : "../../figures/fullChain_PF_MBcaloMatched/12_reverseUnfold/") : "../../figures/fullChain_PF_MBcaloMatched/08_PbPbBChain/";
  TFile *f = TFile::Open(inPath), *fz = TFile::Open(zFilePbPb080);
  if(!f || f->IsZombie() || !fz || fz->IsZombie()){ printf("ERROR: an input did not open\n"); return; }

  // N_Z per coarse class, the chain's own counting
  double nZ[NCoarse], nZtot = 0.;
  for(int c = 0; c < NCoarse; c++){
    nZ[c] = 0.;
    for(int s = coarseSliceLo[c]; s <= coarseSliceHi[c]; s++){
      TH1D *h = nullptr; fz->GetObject(Form("h_dimuonMass_C%d", s), h);
      if(!h){ printf("ERROR: h_dimuonMass_C%d missing\n", s); return; }
      nZ[c] += h->Integral(h->FindBin(zLo080 + 1e-6), h->FindBin(zHi080 - 1e-6));
    }
    nZtot += nZ[c];
  }
  printf("N_Z: "); for(int c = 0; c < NCoarse; c++) printf("%s %.0f (w %.3f)  ", coarseLabel[c], nZ[c], nZ[c]/nZtot); printf("| 0-80%% %.0f\n", nZtot);

  // weighted mean of the class R_Z
  TH1D *rz[NCoarse], *st[NCoarse], *sy[NCoarse];
  for(int c = 0; c < NCoarse; c++){
    f->GetObject(Form("h_nom_b_PbPbOverPP_C%d", c+1), rz[c]); f->GetObject(Form("h_statRel_b_PbPbOverPP_C%d", c+1), st[c]); f->GetObject(Form("h_sysRel_total_b_PbPbOverPP_C%d", c+1), sy[c]);
    if(!rz[c] || !st[c] || !sy[c]){ printf("ERROR: C%d histograms missing\n", c+1); return; }
  }
  TH1D *h = (TH1D*) rz[0]->Clone("rz_0to80"); h->SetDirectory(nullptr); h->Reset();
  TH1D *hs = (TH1D*) h->Clone("rz_0to80_sysRel"); hs->SetDirectory(nullptr);
  const double ptMin = 80., ptMax = 200.;
  printf("%-9s %8s %8s %8s\n", "pT", "R_Z", "stat", "syst");
  for(int i = 1; i <= h->GetNbinsX(); i++){
    const double lo = h->GetBinLowEdge(i), hi = lo + h->GetBinWidth(i);
    if(lo < ptMin - 1e-6 || hi > ptMax + 1e-6) continue;
    double v = 0., e2 = 0., s = 0.; bool ok = true;
    for(int c = 0; c < NCoarse; c++){
      const double w = nZ[c]/nZtot, y = rz[c]->GetBinContent(i);
      if(y <= 0.){ ok = false; break; }
      v += w*y; e2 += pow(w*y*st[c]->GetBinContent(i), 2); s += w*y*sy[c]->GetBinContent(i);
    }
    if(!ok || v <= 0.) continue;
    h->SetBinContent(i, v); h->SetBinError(i, sqrt(e2)); hs->SetBinContent(i, s/v);
    printf("%3.0f-%-5.0f %8.3f %8.3f %8.3f\n", lo, hi, v, sqrt(e2), s);
  }

  // ---- draw
  const int colM = TColor::GetColor(hexCorrected), colC = TColor::GetColor(hexMC);
  TCanvas *cv = new TCanvas("cv080", "", 700, 620);
  cv->SetLeftMargin(0.13); cv->SetRightMargin(0.04); cv->SetTopMargin(0.08); cv->SetBottomMargin(0.13); cv->SetTicks(1, 1);
  const double xMax = 250.;
  TH1F *fr = gPad->DrawFrame(ptMin, 0., xMax, 1.6);
  fr->GetXaxis()->SetTitle("#it{p}_{T}^{jet} (GeV)"); fr->GetYaxis()->SetTitle("#it{b}-jet #it{R}_{Z} / #it{R}_{AA}");
  for(TAxis *ax : {fr->GetXaxis(), fr->GetYaxis()}){ ax->SetTitleFont(42); ax->SetLabelFont(42); ax->SetTitleSize(0.050); ax->SetLabelSize(0.044); ax->SetNdivisions(505); }
  fr->GetYaxis()->SetTitleOffset(1.2); fr->GetXaxis()->SetTitleOffset(1.1);
  TLine *one = new TLine(ptMin, 1., xMax, 1.); one->SetLineStyle(7); one->SetLineColor(kGray+2); one->Draw();

  // CMS 2.76 TeV: open boxes, open squares, stat bars; global box at unity, right edge
  TGraphErrors *gc = new TGraphErrors();
  for(int i = 0; i < cmsBRAA276::nPt; i++){
    const double lo = cmsBRAA276::ptEdges[i], hi = cmsBRAA276::ptEdges[i+1], y = cmsBRAA276::raa[i], s = cmsBRAA276::syst[i];
    TBox *bx = new TBox(lo, y - s, hi, y + s); bx->SetFillStyle(0); bx->SetLineColor(colC); bx->SetLineWidth(2); bx->Draw();
    gc->SetPoint(i, 0.5*(lo + hi), y); gc->SetPointError(i, 0., cmsBRAA276::stat[i]);
  }
  { const double g = hypot(cmsBRAA276::globalPP, cmsBRAA276::globalTAA);   // global box at unity, left edge (free of data there)
    TBox *nb = new TBox(ptMin + 1., 1. - g, ptMin + 7., 1. + g); nb->SetFillColorAlpha(colC, 0.5); nb->SetLineColor(colC); nb->Draw(); }
  gc->SetMarkerStyle(markOpenSquare); gc->SetMarkerSize(1.4); gc->SetMarkerColor(colC); gc->SetLineColor(colC); gc->SetLineWidth(2);

  // this analysis: filled boxes, filled circles
  for(int i = 1; i <= h->GetNbinsX(); i++){
    const double y = h->GetBinContent(i); if(y <= 0.) continue;
    const double lo = h->GetBinLowEdge(i), hi = lo + h->GetBinWidth(i), r = hs->GetBinContent(i);
    TBox *bx = new TBox(lo, y*(1. - r), hi, y*(1. + r)); bx->SetFillColorAlpha(colM, 0.30); bx->SetLineColor(colM); bx->Draw();
  }
  for(int i = 1; i <= h->GetNbinsX(); i++) if(h->GetBinContent(i) <= 0.){ h->SetBinContent(i, -999.); h->SetBinError(i, 0.); }
  gc->Draw("P same");
  styleH(h, hexData, markFilledCircle, 1.3); h->Draw("E1 X0 same");

  TLatex la; la.SetNDC(); la.SetTextAlign(11);
  la.SetTextFont(62); la.SetTextSize(0.044); la.DrawLatex(0.13, 0.935, "CMS Internal");
  la.SetTextFont(42); la.SetTextSize(0.044); la.DrawLatex(0.17, 0.86, "#it{b} jets");
  TLegend *lg = makeLegend(0.17, 0.70, 0.95, 0.84, 0.040);
  TH1D *lM = (TH1D*) h->Clone("leg080M"); lM->SetFillColorAlpha(colM, 0.30); lM->SetLineColor(colM);
  lg->AddEntry(lM, "this analysis: #it{R}_{Z}, PbPb 0-80%, 5.02 TeV", "pf");
  lg->AddEntry(gc, "CMS: #it{R}_{AA}, PbPb 0-100%, 2.76 TeV", "pe");
  lg->Draw();
  // details in the empty lower part of the frame
  la.SetTextSize(0.028);
  la.DrawLatex(0.17, 0.265, "this analysis: anti-#it{k}_{T} #it{R} = 0.4 PF jets, |#it{#eta}^{jet}| < 1.6, #mu tag; 0-80% = #it{N}_{Z}-weighted classes");
  la.DrawLatex(0.17, 0.22,  "CMS: #it{R} = 0.3 calo jets, |#it{#eta}^{jet}| < 2, SV tag; PRL 113 (2014) 132301");
  la.DrawLatex(0.17, 0.175, "box at unity: CMS global 3.6% (pp) #oplus 5.7% (#LT#it{T}_{AA}#GT)");
  savePdfTight(cv, Form("%sbJetRZ_0to80_vsCMS276_PF_MBcaloMatched_JEUppCorr%s.pdf", oDir, rev ? Form("_%s", variant) : ""));
}
