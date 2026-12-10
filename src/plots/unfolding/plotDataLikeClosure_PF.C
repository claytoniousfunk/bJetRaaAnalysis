// Tilted-truth closure of the inclusive-jet unfolding (fixed p_T^-0.3 since 2026-11-05; data-like k earlier that day), as run inside the chain
// (inclusiveJetsPerZSys_PF.C, dataLikeNopt(), 2026-11-05): per system the truth is
// reweighted to the fitted data tilt, folded, and unfolded with the nominal response.
// Top row: unfolded / truth on the reporting axis at N_opt (the residual is the
// "unfolding non-closure" systematic). Bottom row: B^2, V and MSE over the reporting
// bins from 80 GeV vs the number of iterations, N_opt marked. pp, 50-80 ... 0-10%,
// shared-border 2 x 5 grid, CMS style (AN figure, unfolding section).
//
// Input: the tagged inclusive systematics file (g_dlClosure_*, h_dlClosure_uOverT_*).
// Usage, from src/plots/unfolding/:  root -l -b -q plotDataLikeClosure_PF.C
// Writes figures/unfolding/dataLikeClosure_ratio_PF.pdf (top), dataLikeClosure_mse_PF.pdf (bottom, N <= 15),
//        closureRatio_bJets_PF.pdf and closureMSE_bJets_PF.pdf (the same rows for the muon-tagged b jets, means over 80-200 GeV from
//        rootFiles/unfoldTest/optimalIterations_bJets_PF_MCprior.root, scanned to N = 10; 2026-11-06)

#include "TFile.h"
#include "TGraph.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TLine.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TSystem.h"
#include "TRegexp.h"
#include "TMath.h"
#include "TColor.h"
#include "TVectorD.h"
#include "../../../headers/plotting/plotStyle.h"
#include "../../../headers/plotting/gridPads.h"
#include "../../../headers/functions/purityVariant.h"   // nOptPbPbPlus(): PbPb N = N_opt + 1 since 2026-12-10
// label of the N in panel ix (0 = pp): the PbPb panels say N_opt + 1 when that is the nominal rule
inline TString nLab(int ix, int n){ return (ix > 0 && nOptPbPbPlus()) ? Form("#it{N}_{opt} + 1 = %d", n) : Form("#it{N}_{opt} = %d", n); }

// one shared-border row of B^2, V and MSE vs N (log y), pp then peripheral to central;
// gB/gV/gM(sys) fetch the graphs, nOpt(sys) the chosen N
template<class F, class G>
void drawMSERow(const char *cname, F graphs, G nOptOf, double xMax, const char *yTitle, const char *cmsText, const TString &out)
{
  const char *sys[5] = {"pp", "C4", "C3", "C2", "C1"};
  const char *lab[5] = {"pp", "PbPb 50-80%", "PbPb 30-50%", "PbPb 10-30%", "PbPb 0-10%"};
  TCanvas *c2 = new TCanvas(cname, "", 2000, 650);
  GridPads g2 = makeGridPads(c2, 5, 1, 0.065, 0.012, 0.17, 0.10);
  double yLo = 1e30, yHi = 0.;
  for(int ix = 0; ix < 5; ix++){ TGraph *gs[3]; graphs(sys[ix], gs);
    for(int q = 0; q < 3; q++) for(int i = 0; i < gs[q]->GetN(); i++) if(gs[q]->GetX()[i] <= xMax && gs[q]->GetY()[i] > 0.){
      yLo = TMath::Min(yLo, gs[q]->GetY()[i]); yHi = TMath::Max(yHi, gs[q]->GetY()[i]); } }
  yLo = TMath::Power(10., TMath::Floor(TMath::Log10(yLo))); yHi = TMath::Power(10., TMath::Ceil(TMath::Log10(yHi)) + 1.0);   // room for the labels above the curves
  TGraph *legG[3] = {};
  for(int ix = 0; ix < 5; ix++){
    TGraph *gs[3]; graphs(sys[ix], gs); const int nOpt = nOptOf(sys[ix]);
    g2.at(ix, 0)->cd(); gPad->SetLogy();
    TH1F *f2 = gPad->DrawFrame(0.5, yLo, xMax + 0.5, yHi); g2.styleFrame(f2, ix, 0, 0.075);
    // the SAME x labels in every panel (2026-11-16, user: "I would rather have some clipping than the asymmetry"): the axis'
    // own labels are off (styleFrame hides the last one in every panel but the right-most, and the first used to be dropped
    // in the others) and the labels are drawn by hand at the same values in each panel
    f2->GetXaxis()->SetLabelSize(0.); f2->GetXaxis()->SetNdivisions(505);
    // ... on the CANVAS, not in the pad, so a label next to a panel edge is not clipped by it
    { TPad *pd = (TPad*) gPad; const double step = xMax > 30. ? 10. : xMax > 12. ? 5. : 2., pl = pd->GetLeftMargin(), pw = 1. - pl - pd->GetRightMargin();
      const double x0 = pd->GetXlowNDC(), w = pd->GetWNDC(), y0 = pd->GetYlowNDC(), hgt = pd->GetHNDC();
      TPad *p0 = g2.at(0, 0); const double ts = 0.075*TMath::Min(p0->GetWw()*p0->GetAbsWNDC(), p0->GetWh()*p0->GetAbsHNDC());   // pixels: the y labels' size, the same in every panel
      c2->cd(); TLatex xl; xl.SetNDC(); xl.SetTextFont(43); xl.SetTextSize(ts); xl.SetTextAlign(23);
      for(double x = step; x <= xMax + 1e-6; x += step) xl.DrawLatex(x0 + w*(pl + pw*(x - 0.5)/xMax), y0 + hgt*(pd->GetBottomMargin() - 0.025), Form("%.0f", x));
      pd->cd(); }
    const char *hx[3] = {okabeHex[5], okabeHex[1], hexData}; const int mk[3] = {markOpenSquare, markOpenCircle, markFilledCircle};
    for(int q = 0; q < 3; q++){
      TGraph *gg = new TGraph();   // points beyond xMax dropped, so the lines stop at the frame
      for(int i = 0; i < gs[q]->GetN(); i++) if(gs[q]->GetX()[i] <= xMax) gg->SetPoint(gg->GetN(), gs[q]->GetX()[i], gs[q]->GetY()[i]);
      gg->SetMarkerStyle(mk[q]); gg->SetMarkerSize(1.5);
      gg->SetMarkerColor(TColor::GetColor(hx[q])); gg->SetLineColor(TColor::GetColor(hx[q])); gg->SetLineWidth(3);
      gg->Draw("PL same"); if(ix == 0) legG[q] = gg;
    }
    TLine *lo = new TLine(nOpt, yLo, nOpt, yHi/300.); lo->SetLineStyle(7); lo->SetLineWidth(3); lo->SetLineColor(kGray + 2); lo->Draw();
    g2.text(ix, 0, 0.10, lab[ix], 0.075);
    g2.text(ix, 0, 0.21, nLab(ix, nOpt), 0.062);   // under the class label, clear of the curves
    gPad->RedrawAxis();
  }
  g2.at(0, 0)->cd();   // pp's upper right is empty in both rows
  TLegend *lg = makeLegend(0.62, 0.60, 0.97, 0.86, 0.060*g2.sizeScale());
  lg->AddEntry(legG[2], "MSE", "pl"); lg->AddEntry(legG[0], "#it{B}^{2}", "pl"); lg->AddEntry(legG[1], "#it{V}", "pl");
  lg->Draw();
  g2.titles(c2, "Iterations #it{N}", yTitle, 0.060, 0.020, 0.008);
  g2.cmsLabel(c2, "Simulation Internal", cmsText, 1.4);
  savePdfTight(c2, out);
}

void plotDataLikeClosure_PF(const char *in = "../../../rootFiles/systematics/inclJetsPerZSys_PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly.root",
                            const char *bIn = "../../../rootFiles/unfoldTest/optimalIterations_bJets_PF_MCprior.root",
                            TString bTag = "", double bXMax = 10.,
                            const char *bandFile = "",
                            const char *bBandFile = "", bool mcStat = false,
                            bool withNp1 = false)   // 2026-12-10 (user): banded mcStat rows also show N_opt + 1 in the PbPb panels, outputs _Np1   // bBandFile: _smoothSys b results file, banded b ratio row only; mcStat: banded inclusive row with simulation stat. errors
   // 2026-11-16: non-empty = only the two b-jet figures, named ..._bJets_PF<bTag>.pdf (the inclusive
                                                 // and the untagged AN figures are left alone), e.g. bIn ..._MCprior_csvV2_2D7bins.root, "_csvV2_2D7bins"
{
  initPlotStyle();
  const bool bOnly = bTag != "";
  // 2026-12-08: bandFile = a _smoothSys inclusive file -> only the ratio row, with the ASSIGNED non-closure
  // (h_sysRel_unfoldingBias_<sys>_incl, smoothed over pT) as a band, written as ..._withBand.pdf
  const bool band = strlen(bandFile) > 0;
  TFile *fs = band ? TFile::Open(bandFile) : nullptr;
  if(band && (!fs || fs->IsZombie())){ printf("ERROR: %s did not open\n", bandFile); return; }
  TFile *f = TFile::Open(in);
  if(!f || f->IsZombie()){ printf("ERROR: %s did not open\n", in); return; }
  const char *sys[5] = {"pp", "C4", "C3", "C2", "C1"};
  const char *lab[5] = {"pp", "PbPb 50-80%", "PbPb 30-50%", "PbPb 10-30%", "PbPb 0-10%"};

  // unfolded / truth at N_opt
  TCanvas *c1 = new TCanvas("cDL1", "", 2000, strlen(bandFile) > 0 ? 1000 : 650);
  GridPads g1 = makeGridPads(c1, 5, 1, 0.065, 0.012, 0.17, 0.10);
  const double rLo = 0.79, rHi = 1.21;
  const double iLo = band ? 0.82 : rLo, iHi = band ? 1.20 : rHi;   // banded: the same y range as the b-jet row (slides 6 and 8)
  const double tz = band ? 0.68 : 1.;   // the taller canvas scales the text up
  TH1D *legBand = nullptr, *legPts = nullptr, *legNp1 = nullptr;
  for(int ix = 0; ix < 5; ix++){
    TH1D *r = nullptr; f->GetObject(Form("h_dlClosure_uOverT_%s", sys[ix]), r);
    if(!r){ printf("ERROR: scan missing for %s (rerun inclusiveJetsPerZSys_PF.C)\n", sys[ix]); return; }
    int nOpt = 0; sscanf(strstr(r->GetTitle(), "N_opt = ") + 8, "%d", &nOpt);
    double k = 0.; sscanf(strstr(r->GetTitle(), "k = ") + 4, "%lf", &k);
    printf("%-3s N_opt %d  k %+.3f  u/t - 1 (%%):", sys[ix], nOpt, k);
    for(int b = 1; b <= r->GetNbinsX(); b++) if(r->GetBinLowEdge(b) >= 80. - 1e-6) printf(" %.0f-%.0f:%+.1f", r->GetBinLowEdge(b), r->GetXaxis()->GetBinUpEdge(b), 100.*(r->GetBinContent(b) - 1.));
    printf("\n");
    g1.at(ix, 0)->cd();
    TH1F *fr = gPad->DrawFrame(80., iLo, 500., iHi); g1.styleFrame(fr, ix, 0, 0.075);
    if(band){
      TH1D *u = nullptr; fs->GetObject(Form("h_sysRel_unfoldingBias_%s_incl", sys[ix]), u);
      if(!u){ printf("ERROR: h_sysRel_unfoldingBias_%s_incl missing\n", sys[ix]); return; }
      TH1D *hb = (TH1D*) u->Clone(Form("hb_%d", ix));
      for(int b = 1; b <= hb->GetNbinsX(); b++){ hb->SetBinError(b, u->GetBinContent(b)); hb->SetBinContent(b, hb->GetBinLowEdge(b) < 80. - 1e-6 ? -1. : 1.); }
      hb->SetFillColor(kGray); hb->SetLineColor(kGray); hb->SetMarkerSize(0.); hb->Draw("E2 same"); if(ix == 0) legBand = hb;
    }
    fr->GetXaxis()->SetLabelSize(0.075*g1.padW(0)/g1.padW(ix)); fr->GetXaxis()->SetNdivisions(505);
    TLine *one = new TLine(80., 1., 500., 1.); one->SetLineStyle(2); one->SetLineWidth(2); one->SetLineColor(kGray + 2); one->Draw();
    TH1D *h = (TH1D*) r->Clone(Form("rr_%d", ix));
    for(int b = 1; b <= h->GetNbinsX(); b++) if(h->GetBinLowEdge(b) < 80. - 1e-6) h->SetBinContent(b, -1.);
    styleH(h, hexData, markFilledCircle, 2.0); h->SetLineWidth(3);
    if(band){   // 2026-12-08: stat. error bars of the unfolded pseudo-data
      TH1D *e = nullptr; f->GetObject(Form(mcStat ? "h_dlClosure_statMC_%s" : "h_dlClosure_stat_%s", sys[ix]), e);
      if(!e){ printf("ERROR: h_dlClosure_stat_%s missing (rerun inclusiveJetsPerZSys_PF.C)\n", sys[ix]); return; }
      for(int b = 1; b <= h->GetNbinsX(); b++) h->SetBinError(b, e->GetBinContent(b));
    }
    if(band){ h->SetMarkerSize(1.7); h->SetLineWidth(2); }
    h->Draw(band ? "E1 X0 P same" : "P same");
    if(ix == 0) legPts = h;
    if(band && withNp1 && ix > 0){
      TH1D *p1 = nullptr; f->GetObject(Form("h_dlClosure_uOverT_Np1_%s", sys[ix]), p1);
      if(!p1){ printf("ERROR: h_dlClosure_uOverT_Np1_%s missing (rerun inclusiveJetsPerZSys_PF.C)\n", sys[ix]); return; }
      TH1D *hp = (TH1D*) p1->Clone(Form("rp_%d", ix));
      for(int b = 1; b <= hp->GetNbinsX(); b++) if(hp->GetBinLowEdge(b) < 80. - 1e-6) hp->SetBinContent(b, -1.);
      styleH(hp, okabeHex[5], markOpenSquare, 1.7); hp->SetLineWidth(2); hp->Draw("E1 X0 P same"); legNp1 = hp;
    }
    g1.text(ix, 0, 0.10, lab[ix], 0.075*tz);
    g1.text(ix, 0, 0.19, nLab(ix, nOpt), 0.062*tz);
    gPad->RedrawAxis();
  }
  if(band){
    g1.at(0, 0)->cd();   // pp's lower part is empty
    TLegend *lb = makeLegend(0.22, 0.22, 0.97, 0.40, 0.060*tz*g1.sizeScale());
    if(legNp1){ lb->AddEntry(legPts, "closure, #it{N}_{opt}", "pe"); lb->AddEntry(legNp1, "closure, #it{N}_{opt} + 1", "pe"); }
    else lb->AddEntry(legPts, "closure", "pe");
    lb->AddEntry(legBand, "assigned syst.", "f"); lb->Draw();
  }
  g1.titles(c1, "Generator-level jet #it{p}_{T} (GeV)", "Unfolded / truth", 0.060, 0.020, 0.030);
  g1.cmsLabel(c1, "Simulation Internal", "Inclusive jets, truth #times #it{p}_{T}^{+0.3}, nominal #it{N},  #sqrt{#it{s}_{NN}} = 5.02 TeV", 1.4);
  gSystem->mkdir("../../../figures/unfolding", kTRUE);
  if(band){ savePdfTight(c1, TString("../../../figures/unfolding/dataLikeClosure_ratio_PF_withBand") + (mcStat ? "_mcStat" : "") + (legNp1 ? "_Np1" : "") + ".pdf"); return; }
  if(!bOnly) savePdfTight(c1, "../../../figures/unfolding/dataLikeClosure_ratio_PF.pdf");

  // B^2, V, MSE vs N up to 15 iterations (user, 2026-11-06): inclusive (sums, from this file) and
  // muon-tagged b jets (means over 80-200 GeV, optimalIterations_bJets_PF_MCprior.C, scanned to N = 10)
  auto inclG = [&](const char *s, TGraph **g){ f->GetObject(Form("g_dlClosure_bias2_%s", s), g[0]); f->GetObject(Form("g_dlClosure_var_%s", s), g[1]); f->GetObject(Form("g_dlClosure_mse_%s", s), g[2]); };
  auto inclN = [&](const char *s){ TH1D *r = nullptr; f->GetObject(Form("h_dlClosure_uOverT_%s", s), r); int n = 0; sscanf(strstr(r->GetTitle(), "N_opt = ") + 8, "%d", &n); return n; };
  if(!bOnly) drawMSERow("cDL2", inclG, inclN, 15., "Sum over bins from 80 GeV",
             "Inclusive jets, truth #times #it{p}_{T}^{+0.3},  #sqrt{#it{s}_{NN}} = 5.02 TeV", "../../../figures/unfolding/dataLikeClosure_mse_PF.pdf");
  TFile *fb = TFile::Open(bIn);
  if(!fb || fb->IsZombie()){ printf("ERROR: %s did not open\n", bIn); return; }
  TVectorD *nb = nullptr; fb->GetObject("optimalN", nb);
  auto bG = [&](const char *s, TGraph **g){ fb->GetObject(Form("g_bias2_%s", s), g[0]); fb->GetObject(Form("g_var_%s", s), g[1]); fb->GetObject(Form("g_mse_%s", s), g[2]); };
  auto bN = [&](const char *s){ const char *t[5] = {"pp", "C1", "C2", "C3", "C4"}; for(int i = 0; i < 5; i++) if(!strcmp(s, t[i])) return (int) (*nb)[i]; return 0; };
  // b-jet unfolded / truth at N_opt on the reported bins (h_uOverT_<sys>, written since 2026-11-06)
  {
    const bool bb = strlen(bBandFile) > 0;
    TFile *fbs = bb ? TFile::Open(bBandFile) : nullptr;
    if(bb && (!fbs || fbs->IsZombie())){ printf("ERROR: %s did not open\n", bBandFile); return; }
    const double bLo = bb ? 0.82 : rLo, bHi = bb ? 1.20 : rHi, bz = bb ? 0.68 : 1.;
    TH1D *lgB = nullptr, *lgP = nullptr, *lgNp1 = nullptr;
    TCanvas *cb = new TCanvas("cDLbR", "", 2000, bb ? 1000 : 650);
    GridPads gb = makeGridPads(cb, 5, 1, 0.065, 0.012, 0.17, 0.10);
    for(int ix = 0; ix < 5; ix++){
      TH1D *r = nullptr; fb->GetObject(Form("h_uOverT_%s", sys[ix]), r);
      if(!r){ printf("ERROR: h_uOverT_%s missing (rerun optimalIterations_bJets_PF_MCprior.C)\n", sys[ix]); return; }
      printf("b %-3s N_opt %d  u/t - 1 (%%):", sys[ix], bN(sys[ix]));
      for(int b = 1; b <= r->GetNbinsX(); b++) printf(" %.0f-%.0f:%+.1f", r->GetBinLowEdge(b), r->GetXaxis()->GetBinUpEdge(b), 100.*(r->GetBinContent(b) - 1.));
      printf("\n");
      gb.at(ix, 0)->cd();
      TH1F *fr = gPad->DrawFrame(80., bLo, 300., bHi); gb.styleFrame(fr, ix, 0, 0.075);
      if(bb){
        TH1D *u = nullptr; fbs->GetObject(Form("h_sysRel_unfoldingBias_b_%s", sys[ix]), u);
        if(!u){ printf("ERROR: h_sysRel_unfoldingBias_b_%s missing\n", sys[ix]); return; }
        TH1D *hb = new TH1D(Form("hbb_%d", ix), "", r->GetNbinsX(), r->GetXaxis()->GetXbins()->GetArray());
        for(int b = 1; b <= hb->GetNbinsX(); b++){ hb->SetBinContent(b, 1.); hb->SetBinError(b, u->GetBinContent(u->FindBin(hb->GetBinCenter(b)))); }
        hb->SetFillColor(kGray); hb->SetLineColor(kGray); hb->SetMarkerSize(0.); hb->Draw("E2 same"); if(ix == 0) lgB = hb;
      }
      fr->GetXaxis()->SetLabelSize(0.075*gb.padW(0)/gb.padW(ix)); fr->GetXaxis()->SetNdivisions(505);
      TLine *one = new TLine(80., 1., 300., 1.); one->SetLineStyle(2); one->SetLineWidth(2); one->SetLineColor(kGray + 2); one->Draw();
      TH1D *h = (TH1D*) r->Clone(Form("rb_%d", ix));
      if(bb && mcStat){
        TH1D *e = nullptr; fb->GetObject(Form("h_uOverT_mcStat_%s", sys[ix]), e);
        if(!e){ printf("ERROR: h_uOverT_mcStat_%s missing (rerun optimalIterations_bJets_PF_MCprior.C)\n", sys[ix]); return; }
        for(int b = 1; b <= h->GetNbinsX(); b++) h->SetBinError(b, e->GetBinError(b));
      }
      if(!bb) for(int b = 1; b <= h->GetNbinsX(); b++) h->SetBinError(b, 0.);   // the residual only, as the inclusive row
      styleH(h, hexData, markFilledCircle, bb ? 1.7 : 2.0); h->SetLineWidth(bb ? 2 : 3); h->Draw(bb ? "E1 X0 P same" : "P same");
      if(ix == 0) lgP = h;
      if(bb && mcStat && withNp1 && ix > 0){
        TH1D *p1 = nullptr; fb->GetObject(Form("h_uOverT_mcStat_Np1_%s", sys[ix]), p1);
        if(!p1){ printf("ERROR: h_uOverT_mcStat_Np1_%s missing (rerun optimalIterations_bJets_PF_MCprior.C)\n", sys[ix]); return; }
        TH1D *hp = (TH1D*) p1->Clone(Form("rbp_%d", ix));
        styleH(hp, okabeHex[5], markOpenSquare, 1.7); hp->SetLineWidth(2); hp->Draw("E1 X0 P same"); lgNp1 = hp;
      }
      gb.text(ix, 0, 0.10, lab[ix], 0.075*bz);
      gb.text(ix, 0, bb ? 0.19 : 0.21, nLab(ix, bN(sys[ix])), 0.062*bz);
      gPad->RedrawAxis();
    }
    if(bb){
      gb.at(0, 0)->cd();
      TLegend *lb = makeLegend(0.22, 0.22, 0.97, 0.40, 0.060*bz*gb.sizeScale());
      if(lgNp1){ lb->AddEntry(lgP, "closure, #it{N}_{opt}", "pe"); lb->AddEntry(lgNp1, "closure, #it{N}_{opt} + 1", "pe"); }
      else lb->AddEntry(lgP, "closure", "pe");
      lb->AddEntry(lgB, "assigned syst.", "f"); lb->Draw();
    }
    gb.titles(cb, "Generator-level jet #it{p}_{T} (GeV)", "Unfolded / truth", 0.060, 0.020, 0.030);
    gb.cmsLabel(cb, "Simulation Internal", "Muon-tagged #it{b} jets, truth #times #it{p}_{T}^{+0.3}, nominal #it{N},  #sqrt{#it{s}_{NN}} = 5.02 TeV", 1.4);
    savePdfTight(cb, "../../../figures/unfolding/closureRatio_bJets_PF" + bTag + (bb ? (mcStat ? (lgNp1 ? "_withBand_mcStat_Np1.pdf" : "_withBand_mcStat.pdf") : "_withBand.pdf") : ".pdf"));
    if(bb) return;
  }
  drawMSERow("cDLb", bG, bN, bXMax, "Mean over 80-300 GeV",
             "Muon-tagged #it{b} jets, truth #times #it{p}_{T}^{+0.3},  #sqrt{#it{s}_{NN}} = 5.02 TeV", "../../../figures/unfolding/closureMSE_bJets_PF" + bTag + ".pdf");
}
