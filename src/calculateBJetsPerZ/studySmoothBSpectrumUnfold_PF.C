// Do the point-to-point fluctuations of the MEASURED muon-tagged b-jet spectrum (statistics and, mostly, the
// per-window b-purity fit errors, which are inside bJetPt_meas) create features after unfolding?
// (2026-11-19, user: "Fit the muon-tagged b-jet spectra to a smooth function, unfold it with the response matrix,
// and see where it ends up. Compare with just unfolding the actual data points.")
//
// Per system (pp and the four PbPb classes):
//   data    the chain's unfolding input, measured b spectrum = muon-tagged x purity (PbPb bJetPt_meas_<cls> of
//           bJetChain_PFJets_PbPb_dedicatedPurity<chainTag>.root; pp h_bJetPt_measured of
//           unfoldedBJetSpectrum_PFJets_pp<chainTag>.root, a density);
//   smooth  the same spectrum replaced, in every bin above the reco floor with content, by the bin integral of a
//           log-polynomial fit ln(dN/dpT) = sum_k p_k ln(pT/100)^k (jeuFitSpectrum of jeuShift.h, fitted to the bin
//           AVERAGES; 2nd argument order, 4 by default) over those bins; the data errors are kept. Order 4 is the lowest
//           that describes pp (chi2/ndf 2026-11-19: order 2 / 3 / 4 = 71/8, 24.5/7, 9.9/6); a poor fit is itself a
//           'smoothing' bias (order 3 moves the pp unfolded spectrum up by 3-4% at 90-150 GeV), so check the chi2.
// Both unfolded with the chain's own response, floor and N (unfoldOnExt of bJetUnfoldExt.h): PbPb resp_<cls> as
// stored by the chain (clipped, JER-smeared, extended axis); pp rebuilt as unfoldBJetSpectrum_caloJets_pp.C does
// (ppRespFiles, clipResponseOutliers, jerSmear::nominal, rebin2DTo). The data unfolding is checked against the
// chain's stored unfolded spectrum (must agree to ~1e-6; mismatches are printed): run with the environment of the
// chain run (7-bin nominal: BJET_NITER=opt; BJET_JER_SCHEME=hin18014 for chain files made before the 2026-11-19
// JER scheme change; the 7-bin nominal on disk was rebuilt 2026-11-19 ~11:00 with the unsmeared default).
// R_Z(b): every correction after the unfolding (muon efficiency, tag frequency, N_Z, bin width) is a per-bin factor
// common to both, so R_Z(b, smooth) = R_Z(b, nominal) x [U_smooth / U_data]_PbPb / [U_smooth / U_data]_pp, with
// R_Z(b, nominal) and its uncertainties from the results file (fileTag).
//
// Figures (figures/fullChain_PF_MBcaloMatched/14_fileTag/):
//   smoothUnfold_spectra<chainTag>_ord<k>.pdf  1x5 row pp, 50-80 ... 0-10%: top data / fit at reco level (data errors),
//                                              bottom U_smooth / U_data with the nominal unfolded stat. error as a band
//   smoothUnfold_RZb<chainTag>_ord<k>.pdf      1x4 row: R_Z(b) nominal (stat., syst. boxes) and smooth-input; ratio below
// Output: rootFiles/BJetPerZ_PFJets/smoothUnfold_PF<chainTag>_ord<k>.root
//
// Usage, from src/calculateBJetsPerZ/:
//   BJET_NITER=opt root -l -b -q -e 'gSystem->Load("/home/clayton/Programs/RooUnfold/build/libRooUnfold.so"); gInterpreter->AddIncludePath("/home/clayton/Programs/RooUnfold/build");' 'studySmoothBSpectrumUnfold_PF.C+'
#if !(defined(__CINT__) || defined(__CLING__)) || defined(__ACLIC__)
#include "RooUnfoldResponse.h"
#include "RooUnfoldBayes.h"
#endif
#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLine.h"
#include "TLatex.h"
#include "TBox.h"
#include "TSystem.h"
#include "../../headers/functions/bJetUnfoldExt.h"
#include "../../headers/functions/clipResponseOutliers.h"
#include "../../headers/functions/jerSmear.h"
#include "../../headers/functions/jeuShift.h"
#include "../../headers/functions/jetCollectionInputs.h"
#include "../../headers/plotting/plotStyle.h"
#include "../../headers/plotting/gridPads.h"

namespace ssu {
// counts with every bin above the floor and with content replaced by the fit's bin integral; fit info returned
TH1D* smoothCounts(TH1D *cnt, double floor, int order, const char *name, double &chi2, int &ndf, TH1D *&fitCnt){
  TH1D *in = (TH1D*) cnt->Clone(Form("%s_fitIn", name)); in->SetDirectory(nullptr);
  for(int b = 1; b <= in->GetNbinsX(); b++) if(in->GetXaxis()->GetBinUpEdge(b) <= floor + 1e-6){ in->SetBinContent(b, 0.); in->SetBinError(b, 0.); }
  const std::vector<double> p = jeuFitSpectrum(in, order);
  chi2 = jeuLastFit().chi2; ndf = jeuLastFit().ndf;
  TH1D *o = (TH1D*) cnt->Clone(name); o->SetDirectory(nullptr);
  fitCnt = (TH1D*) cnt->Clone(Form("%s_fit", name)); fitCnt->Reset(); fitCnt->SetDirectory(nullptr);
  for(int b = 1; b <= o->GetNbinsX(); b++){
    if(in->GetBinContent(b) <= 0.) continue;
    const double v = jeuFitInt(p, o->GetXaxis()->GetBinLowEdge(b), o->GetXaxis()->GetBinUpEdge(b));
    o->SetBinContent(b, v); fitCnt->SetBinContent(b, v);
  }
  delete in;
  return o;
}
std::vector<double> edgesOf(const TH1 *h){ std::vector<double> e; for(int b = 1; b <= h->GetNbinsX() + 1; b++) e.push_back(h->GetXaxis()->GetBinLowEdge(b)); return e; }
}

void studySmoothBSpectrumUnfold_PF(TString chainTag = "_csvV2_2D7bins_nIterOpt", int order = 4,
                                   TString fileTag = "_noFlatJEU_fakeGeoOnly_csvV2_2D7bins_nIterOpt_noRecoFloor_normSep_noStitch",
                                   double ptLo = 80., double ptHi = 200.){
  initPlotStyle();
  setJetCollection("PFJets");
  const TString repo = "/home/clayton/Analysis/code/bJetRaaAnalysis";
  const TString pChain = repo + "/rootFiles/BJetPerZ_PFJets/bJetChain_PFJets_PbPb_dedicatedPurity" + chainTag + ".root";
  const TString pPP    = repo + "/rootFiles/CorrectedBJetSpectra/Data/unfoldedBJetSpectrum_PFJets_pp" + chainTag + ".root";
  const TString pRes   = repo + "/rootFiles/systematics/bJetsPerZSys_PF_MBcaloMatched_JEUppCorr" + fileTag + ".root";
  TFile *fC = TFile::Open(pChain), *fP = TFile::Open(pPP), *fR = TFile::Open(pRes);
  if(!fC || fC->IsZombie() || !fP || fP->IsZombie() || !fR || fR->IsZombie()){ printf("ERROR: inputs\n  %s\n  %s\n  %s\n", pChain.Data(), pPP.Data(), pRes.Data()); return; }
  const double floor = bRecoFloorPF();
  printf("chain %s\npp    %s\nres   %s\nfloor %.0f GeV, N pp %d, PbPb %d %d %d %d (0-10 ... 50-80%%), JER: %s, fit order %d\n",
         pChain.Data(), pPP.Data(), pRes.Data(), floor, bNIterPP, bNIterPbPb[0], bNIterPbPb[1], bNIterPbPb[2], bNIterPbPb[3], jerSmear::tagText(), order);

  // pp response as unfoldBJetSpectrum_caloJets_pp.C
  TH1D *ppMeasD = (TH1D*) fP->Get("h_bJetPt_measured"), *ppUnfD = (TH1D*) fP->Get("h_bJetPt_unfolded");
  if(!ppMeasD || !ppUnfD){ printf("ERROR: pp histograms\n"); return; }
  const std::vector<double> E = ssu::edgesOf(ppMeasD); const int nA = (int) E.size();
  TH2D *rpp = nullptr;
  for(const std::string &fn : ppRespFiles){
    TFile *f = TFile::Open(Form("%s%s", ppRespDir, fn.c_str())); TH2D *r = nullptr;
    if(f && !f->IsZombie()) f->GetObject(ppRespName, r);
    if(!r){ printf("ERROR: %s missing in %s\n", ppRespName, fn.c_str()); return; }
    if(!rpp){ rpp = (TH2D*) r->Clone("rppNative"); rpp->SetDirectory(nullptr); } else rpp->Add(r);
  }
  clipResponseOutliers(rpp, 100., true, "pp");
  { TH2D *sm = jerSmear::nominal(rpp, "rppJER"); delete rpp; rpp = sm; }
  const std::vector<double> extE = bExtEdges(nA, &E[0]);
  TH2D *Rpp = rebin2DTo(rpp, extE, "Rpp");

  // systems: 0 = pp, 1..4 = C1 (0-10%) ... C4 (50-80%)
  const char *sysTag[5] = {"pp", "C1", "C2", "C3", "C4"};
  TH1D *ratioReco[5], *ratioUnf[5], *statUnf[5];
  TFile *out = TFile::Open(repo + Form("/rootFiles/BJetPerZ_PFJets/smoothUnfold_PF%s_ord%d.root", chainTag.Data(), order), "RECREATE");
  for(int s = 0; s < 5; s++){
    TH1D *meas, *unfStored; TH2D *R; int N;
    if(s == 0){
      meas = (TH1D*) ppMeasD->Clone("meas_pp"); meas->SetDirectory(nullptr);
      for(int b = 1; b <= meas->GetNbinsX(); b++){ const double w = meas->GetBinWidth(b); meas->SetBinContent(b, meas->GetBinContent(b)*w); meas->SetBinError(b, meas->GetBinError(b)*w); }
      unfStored = (TH1D*) ppUnfD->Clone("unfStored_pp"); unfStored->SetDirectory(nullptr);
      for(int b = 1; b <= unfStored->GetNbinsX(); b++){ const double w = unfStored->GetBinWidth(b); unfStored->SetBinContent(b, unfStored->GetBinContent(b)*w); unfStored->SetBinError(b, unfStored->GetBinError(b)*w); }
      R = Rpp; N = bNIterPP;
    } else {
      meas = (TH1D*) fC->Get(Form("bJetPt_meas_%s", sysTag[s])); unfStored = (TH1D*) fC->Get(Form("bJetPt_unf_%s", sysTag[s]));
      R = (TH2D*) fC->Get(Form("resp_%s", sysTag[s])); N = bNIterPbPb[s-1];
      if(!meas || !unfStored || !R){ printf("ERROR: %s chain histograms missing\n", sysTag[s]); return; }
      if(meas->GetNbinsX() != nA - 1){ printf("ERROR: %s axis differs from pp\n", sysTag[s]); return; }
    }
    double chi2; int ndf; TH1D *fitCnt;
    TH1D *smooth = ssu::smoothCounts(meas, floor, order, Form("smooth_%s", sysTag[s]), chi2, ndf, fitCnt);
    TH1D *uD = unfoldOnExt<RooUnfoldResponse, RooUnfoldBayes>(R, meas, nA, &E[0], floor, N, Form("uData_%s", sysTag[s]));
    TH1D *uS = unfoldOnExt<RooUnfoldResponse, RooUnfoldBayes>(R, smooth, nA, &E[0], floor, N, Form("uSmooth_%s", sysTag[s]));
    double dmax = 0.;
    for(int b = 1; b < nA; b++){ const double a = unfStored->GetBinContent(b); if(a > 0.) dmax = std::max(dmax, fabs(uD->GetBinContent(b)/a - 1.)); }
    printf("\n== %s  N = %d  fit chi2/ndf = %.1f / %d   data unfolding vs chain: max |rel diff| = %.1e%s\n", sysTag[s], N, chi2, ndf, dmax, dmax > 1e-4 ? "   <-- MISMATCH" : "");
    ratioReco[s] = (TH1D*) meas->Clone(Form("h_dataOverFit_%s", sysTag[s])); ratioReco[s]->SetDirectory(nullptr);
    ratioUnf[s]  = (TH1D*) uS->Clone(Form("h_unfSmoothOverData_%s", sysTag[s])); ratioUnf[s]->SetDirectory(nullptr);
    statUnf[s]   = (TH1D*) uD->Clone(Form("h_unfDataStatRel_%s", sysTag[s])); statUnf[s]->SetDirectory(nullptr);
    printf("  bin        data/fit (reco)        U_smooth/U_data   U_data stat\n");
    for(int b = 1; b < nA; b++){
      const double f = fitCnt->GetBinContent(b), m = meas->GetBinContent(b), d = uD->GetBinContent(b);
      ratioReco[s]->SetBinContent(b, f > 0. ? m/f : -9.); ratioReco[s]->SetBinError(b, f > 0. ? meas->GetBinError(b)/f : 0.);
      ratioUnf[s]->SetBinContent(b, d > 0. ? uS->GetBinContent(b)/d : -9.); ratioUnf[s]->SetBinError(b, 0.);
      statUnf[s]->SetBinContent(b, d > 0. ? uD->GetBinError(b)/d : 0.); statUnf[s]->SetBinError(b, 0.);
      printf("  %3.0f-%3.0f   %6.3f +- %.3f          %6.3f           %.3f\n", E[b-1], E[b], ratioReco[s]->GetBinContent(b), ratioReco[s]->GetBinError(b), ratioUnf[s]->GetBinContent(b), statUnf[s]->GetBinContent(b));
    }
    out->cd(); meas->Write(Form("h_meas_%s", sysTag[s])); smooth->Write(); uD->Write(); uS->Write(); ratioReco[s]->Write(); ratioUnf[s]->Write(); statUnf[s]->Write();
  }

  // ---- figure 1: reco data / fit and unfolded smooth / data
  const int NS = 5; const int sOrd[NS] = {0, 4, 3, 2, 1}; const char *sName[NS] = {"pp", "50-80%", "30-50%", "10-30%", "0-10%"};
  const TString figDir = repo + "/figures/fullChain_PF_MBcaloMatched/14_fileTag/";
  gSystem->mkdir(figDir, kTRUE);
  {
    TCanvas *cv = new TCanvas("cvSU", "", 2300, 1000);
    GridPads g = makeGridPads(cv, NS, 2, 0.065, 0.01, 0.12, 0.075);
    const double fs = 0.055, rLo[2] = {0.6, 0.75}, rHi[2] = {1.4, 1.25};
    for(int row = 0; row < 2; row++) for(int i = 0; i < NS; i++){
      const int s = sOrd[i]; g.at(i, row)->cd();
      TH1F *fr = gPad->DrawFrame(ptLo, rLo[row], ptHi, rHi[row]); g.styleFrame(fr, i, row, fs);
      fr->GetXaxis()->SetLabelFont(43); fr->GetXaxis()->SetLabelSize(row == 1 ? 32 : 0); fr->GetXaxis()->SetNdivisions(505);
      fr->GetYaxis()->SetLabelFont(43); fr->GetYaxis()->SetLabelSize(i == 0 ? 32 : 0); fr->GetYaxis()->SetNdivisions(505);
      if(row == 0) fr->GetYaxis()->ChangeLabel(1, -1, 0.);
      if(row == 1) for(int b = 1; b <= statUnf[s]->GetNbinsX(); b++){
        const double lo = statUnf[s]->GetBinLowEdge(b), hi = statUnf[s]->GetXaxis()->GetBinUpEdge(b), e = statUnf[s]->GetBinContent(b);
        if(lo < ptLo - 1e-6 || hi > ptHi + 1e-6 || e <= 0.) continue;
        TBox *bx = new TBox(lo, 1. - e, hi, 1. + e); bx->SetFillColorAlpha(kGray + 1, 0.45); bx->SetLineWidth(0); bx->Draw();
      }
      TLine *one = new TLine(ptLo, 1., ptHi, 1.); one->SetLineStyle(2); one->SetLineColor(kGray + 2); one->SetLineWidth(2); one->Draw();
      TH1D *h = (TH1D*) (row == 0 ? ratioReco[s] : ratioUnf[s])->Clone(Form("draw%d_%d", row, s)); h->SetDirectory(nullptr);
      for(int b = 1; b <= h->GetNbinsX(); b++) if(h->GetBinLowEdge(b) < ptLo - 1e-6 || h->GetXaxis()->GetBinUpEdge(b) > ptHi + 1e-6){ h->SetBinContent(b, -9.); h->SetBinError(b, 0.); }
      if(row == 0){ styleH(h, hexData, markFilledCircle, 2.6); h->SetLineWidth(3); h->Draw("E1 SAME"); }
      else { styleH(h, okabeHex[5], markFilledSquare, 2.6); h->SetLineWidth(3); h->Draw("P HIST SAME"); }
      gPad->RedrawAxis();
      if(row == 0) g.text(i, 0, 0.10, sName[i], 0.065, 62);
      if(i == 0){
        const double fL = gPad->GetLeftMargin(), fW = 1. - fL - gPad->GetRightMargin();
        TLegend *lg = new TLegend(fL + 0.04*fW, row == 0 ? 0.05 : 0.70, fL + fW, row == 0 ? 0.20 : 0.95);
        lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextFont(43); lg->SetTextSize(28);
        if(row == 0) lg->AddEntry(h, "measured / smooth fit", "pe");
        else { lg->AddEntry(h, "unf. (fit) / unf. (data)", "p"); TBox *dum = new TBox(); dum->SetFillColorAlpha(kGray + 1, 0.45); dum->SetLineWidth(0); lg->AddEntry(dum, "unf. (data) stat.", "f"); }
        lg->Draw();
      }
    }
    cv->cd();
    TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.040); t.SetTextAlign(21);
    t.DrawLatex(g.lm + (1. - g.lm - g.rm)/2., 0.018, "#it{p}_{T}^{jet} (GeV)");
    t.SetTextAngle(90); t.SetTextSize(0.032);
    t.DrawLatex(0.020, g.bm + 0.75*(1. - g.tm - g.bm), "reco: meas. / fit");
    t.DrawLatex(0.020, g.bm + 0.25*(1. - g.tm - g.bm), "unfolded: fit / data");
    g.cmsLabel(cv, "Internal", "#it{b} jets, 5.02 TeV", 1.0);
    savePdfTight(cv, figDir + Form("smoothUnfold_spectra%s_ord%d.pdf", chainTag.Data(), order));
  }

  // ---- figure 2: R_Z(b)
  {
    const int NCOL = 4; const int colC[NCOL] = {4, 3, 2, 1}; const char *colName[NCOL] = {"50-80%", "30-50%", "10-30%", "0-10%"};
    TH1D *hNom[NCOL], *hSm[NCOL], *hR[NCOL], *ySys[NCOL], *sRel[NCOL];
    printf("\nR_Z(b): nominal -> smooth input (ratio)\n");
    for(int i = 0; i < NCOL; i++){
      const int c = colC[i];
      TH1D *n = (TH1D*) fR->Get(Form("h_nom_b_PbPbOverPP_C%d", c)), *sn = (TH1D*) fR->Get(Form("h_statRel_b_PbPbOverPP_C%d", c)), *yn = (TH1D*) fR->Get(Form("h_sysRel_total_b_PbPbOverPP_C%d", c));
      if(!n || !sn || !yn){ printf("ERROR: results C%d missing\n", c); return; }
      if(n->GetNbinsX() != nA - 1){ printf("ERROR: results axis differs\n"); return; }
      hNom[i] = (TH1D*) n->Clone(Form("hNomRZ%d", c)); hNom[i]->SetDirectory(nullptr);
      hSm[i] = (TH1D*) n->Clone(Form("h_RZb_smooth_C%d", c)); hSm[i]->SetDirectory(nullptr);
      hR[i] = (TH1D*) n->Clone(Form("h_RZb_smoothOverNom_C%d", c)); hR[i]->SetDirectory(nullptr);
      ySys[i] = yn; sRel[i] = sn;
      printf("%-7s", colName[i]);
      for(int b = 1; b < nA; b++){
        const bool in = E[b-1] > ptLo - 1e-6 && E[b] < ptHi + 1e-6 && n->GetBinContent(b) > 0.;
        const double rp = ratioUnf[c]->GetBinContent(b), r0 = ratioUnf[0]->GetBinContent(b);
        if(!in || rp <= 0. || r0 <= 0.){ for(TH1D *h : {hNom[i], hSm[i], hR[i]}){ h->SetBinContent(b, -9.); h->SetBinError(b, 0.); } continue; }
        const double f = rp/r0, v = n->GetBinContent(b);
        hNom[i]->SetBinError(b, v*sn->GetBinContent(b));
        hSm[i]->SetBinContent(b, v*f); hSm[i]->SetBinError(b, 0.);
        hR[i]->SetBinContent(b, f); hR[i]->SetBinError(b, 0.);
        printf("  %3.0f-%3.0f %.3f -> %.3f (x%.3f, stat %.1f%%)", E[b-1], E[b], v, v*f, f, 100.*sn->GetBinContent(b));
      }
      printf("\n");
      out->cd(); hSm[i]->Write(); hR[i]->Write();
    }
    TCanvas *cv = new TCanvas("cvSURZ", "", 2000, 1000);
    GridPads g = makeGridPads(cv, NCOL, 2, 0.06, 0.01, 0.12, 0.075);
    const double split = g.bm + 0.33*(1. - g.bm - g.tm);
    for(int i = 0; i < NCOL; i++){
      TPad *t = g.at(i, 0), *b = g.at(i, 1); double x1, y1, x2, y2;
      t->GetPadPar(x1, y1, x2, y2); t->SetPad(x1, split, x2, y2); t->SetTopMargin(g.tm/(1. - split));
      b->GetPadPar(x1, y1, x2, y2); b->SetPad(x1, 0., x2, split); b->SetBottomMargin(g.bm/split);
    }
    const double fs = 0.055;
    for(int i = 0; i < NCOL; i++){
      g.at(i, 0)->cd();
      TH1F *fr = gPad->DrawFrame(ptLo, 0., ptHi, 1.2); g.styleFrame(fr, i, 0, fs);
      fr->GetYaxis()->SetLabelFont(43); fr->GetYaxis()->SetLabelSize(i == 0 ? 34 : 0); fr->GetYaxis()->ChangeLabel(1, -1, 0.); fr->GetXaxis()->SetNdivisions(505);
      TLine *one = new TLine(ptLo, 1., ptHi, 1.); one->SetLineStyle(2); one->SetLineColor(kGray + 2); one->SetLineWidth(2); one->Draw();
      for(int b = 1; b <= hNom[i]->GetNbinsX(); b++){ const double y = hNom[i]->GetBinContent(b); if(y <= 0.) continue;
        const double e = y*ySys[i]->GetBinContent(b);
        TBox *bx = new TBox(hNom[i]->GetBinLowEdge(b), y - e, hNom[i]->GetXaxis()->GetBinUpEdge(b), y + e); bx->SetFillColorAlpha(kGray + 1, 0.45); bx->SetLineWidth(0); bx->Draw(); }
      styleH(hNom[i], hexData, markOpenCircle, 3.0); hNom[i]->SetLineWidth(3); hNom[i]->Draw("E1 X0 SAME");
      styleH(hSm[i], okabeHex[5], markFilledSquare, 2.4); hSm[i]->Draw("P HIST SAME");
      gPad->RedrawAxis();
      g.text(i, 0, 0.10, colName[i], 0.065, 62);
      if(i == 0){
        const double fL = gPad->GetLeftMargin(), fW = 1. - fL - gPad->GetRightMargin();
        TLegend *lg = new TLegend(fL + 0.04*fW, 0.04, fL + fW, 0.22);
        lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextFont(43); lg->SetTextSize(30);
        lg->AddEntry(hNom[i], "nominal (syst.)", "pe"); lg->AddEntry(hSm[i], "smooth-fit input", "p"); lg->Draw();
      }
      g.at(i, 1)->cd();
      TH1F *fb = gPad->DrawFrame(ptLo, 0.75, ptHi, 1.25); g.styleFrame(fb, i, 1, fs);
      fb->GetXaxis()->SetLabelFont(43); fb->GetXaxis()->SetLabelSize(34); fb->GetXaxis()->SetNdivisions(505);
      fb->GetYaxis()->SetLabelFont(43); fb->GetYaxis()->SetLabelSize(i == 0 ? 34 : 0); fb->GetYaxis()->SetNdivisions(504); fb->GetXaxis()->SetTickLength(0.03*0.67/0.33);
      for(int b = 1; b <= hNom[i]->GetNbinsX(); b++){ if(hNom[i]->GetBinContent(b) <= 0.) continue; const double e = sRel[i]->GetBinContent(b);
        TBox *bx = new TBox(hNom[i]->GetBinLowEdge(b), 1. - e, hNom[i]->GetXaxis()->GetBinUpEdge(b), 1. + e); bx->SetFillColorAlpha(kGray + 1, 0.45); bx->SetLineWidth(0); bx->Draw(); }
      TLine *u = new TLine(ptLo, 1., ptHi, 1.); u->SetLineStyle(2); u->SetLineColor(kGray + 2); u->SetLineWidth(2); u->Draw();
      styleH(hR[i], okabeHex[5], markFilledSquare, 2.4); hR[i]->Draw("P HIST SAME");
      if(i == 0){ const double fL = gPad->GetLeftMargin(), fW = 1. - fL - gPad->GetRightMargin();
        TLegend *lg = new TLegend(fL + 0.04*fW, 0.80 - 0.10, fL + fW, 0.93); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextFont(43); lg->SetTextSize(26);
        TBox *dum = new TBox(); dum->SetFillColorAlpha(kGray + 1, 0.45); dum->SetLineWidth(0); lg->AddEntry(dum, "nominal stat.", "f"); lg->Draw(); }
      gPad->RedrawAxis();
    }
    cv->cd();
    TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.040); t.SetTextAlign(21);
    t.DrawLatex(g.lm + (1. - g.lm - g.rm)/2., 0.018, "#it{p}_{T}^{jet} (GeV)");
    t.SetTextAngle(90); t.DrawLatex(0.018, split + 0.5*(1. - g.tm - split), "#it{b}-jet #it{R}_{Z}");
    t.SetTextSize(0.030); t.DrawLatex(0.018, g.bm + 0.5*(split - g.bm), "smooth / nom.");
    g.cmsLabel(cv, "Internal", "PbPb / pp (5.02 TeV)", 1.0);
    savePdfTight(cv, figDir + Form("smoothUnfold_RZb%s_ord%d.pdf", chainTag.Data(), order));
  }
  out->Close();
}
