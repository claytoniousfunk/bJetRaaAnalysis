// COPY of studyCSVv2BJetFraction_PF.C with the CSVv2-cut purities refitted at the NATURAL g->bb share of the
// b template (2026-11-11, user: "now again with natural g->bb share"). Same figure layout, same ptRel-only
// reference and MC gen fraction.
//
// The CSVv2 chains of studyCSVv2BJetFraction_PF.C are the 11-02 state (b template natural + 0.175 absolute,
// no PbPb uncorrelated-pair subtraction). The chain code has changed since (JER smearing, reco floor, N_opt,
// buffer purity, published N_Z), so a natural-share run cannot be compared to the 11-02 files directly.
// Instead the natural-share chains are divided by a REFERENCE chain run with today's code and the 11-02 fit
// settings (CSVv2 > 0.54, natural + 0.175, no fake-pair subtraction), and that ratio is applied to the
// 11-02 CSVv2-loose fraction:
//   f_b(wp, natural) = f_b(loose, 11-02) x bJetsPerZ(wp, natural) / bJetsPerZ(loose, natural + 0.175)
// with both chains from today's code, so only the purity (working point and g->bb share) changes.
// f_b(loose, 11-02) = h_nom_bOverIncl of the restored nominal _csvV2loose results file.
// Statistical error: that fraction's, with the reference chain's b-spectrum stat. swapped for the variant's.
//
// Run first (fits, purity files, chains; see runCSVv2CutGSVariant_PF.C):
//   runCSVv2CutGSVariant_PF.C("nat"), ("absRef"); makeCSVv2Purity{File_pp_PF,File_PF_PbPb}.C(5.0, "<tag>");
//   per wp with BJET_PURITY_VARIANT=csvV2_<wp>_gsNatNoFakeSub (and csvV2_loose_gsAbsNoFakeSub for the reference)
//   the four pp steps and bJetChain_caloJets_PbPb.C("dedicated","PFJets","","","","_csvV2<wp>_gsNatNoFakeSub")
//
// gsMode "rel" (2026-11-11, user: "again for the multiplicative (relative) g->bb enhancement"): natural x 1.175,
//   chains _csvV2<wp>_gsRelNoFakeSub (runCSVv2CutGSVariant_PF.C("rel")), same reference, figure ..._gsRel.pdf
// Figure: figures/bPurity/PFJets_PbPb/csvV2/bJetFraction_allWPs_vsGen_gsNat.pdf
// Usage, from src/plots/bPurity/:  root -l -b -q studyCSVv2BJetFraction_gsNat_PF.C
#include "TH2.h"
#include "TCanvas.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TLine.h"
#include "../../../headers/plotting/plotStyle.h"
#include "../../../headers/plotting/gridPads.h"

void studyCSVv2BJetFraction_gsNat_PF(TString gsMode = "nat"){
  initPlotStyle();
  const TString repo = "/home/clayton/Analysis/code/bJetRaaAnalysis";
  const TString fracName  = repo + "/rootFiles/systematics/bJetsPerZSys_PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly_noRecoFloor_normSep_noStitch.root";
  const TString chainBase = repo + "/rootFiles/BJetPerZ_PFJets/bJetChain_PFJets_PbPb_dedicatedPurity";
  const TString ppMC = repo + "/rootFiles/scanningOuput/PYTHIA/PYTHIA_DiJet_manualJEC_pThat-15_mu12_pTmu-15to999_tight_vzReweight_jetTrkMaxFilter_removeHYDJETjet0p35CutOnGen_WDecayFilter_axisSmearScan_genMuTagFix_2026-10-24.root";
  const TString phMC = repo + "/rootFiles/scanningOuput/PYTHIAHYDJET/PYTHIAHYDJET_manualJEC_DiJet_pThat-30_mu12_pTmu-15to999_tight_vzReweight_hiBinShift-10_jetTrkMaxFilter_doPThatCorrelationFilterTight_removeUnmatchedJets_WDecayFilter_genMuTagFix_2026-10-26_ultraFineCentBins.root";
  const int NWP = 4; const char *wp[NWP] = {"loose", "medium", "shapes", "tight"}; const double cut[NWP] = {0.54, 0.84, 0.90, 0.96};
  const int NCOL = 5; const char *colName[NCOL] = {"pp", "50-80%", "30-50%", "10-30%", "0-10%"}, *sys[NCOL] = {"pp", "C4", "C3", "C2", "C1"};
  const int slc[NCOL][2] = {{0, 0}, {11, 16}, {7, 10}, {3, 6}, {1, 2}};
  const TString looseName = repo + "/rootFiles/systematics/bJetsPerZSys_PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly_csvV2loose_noRecoFloor_normSep_noStitch.root";
  if(gsMode != "nat" && gsMode != "rel"){ printf("ERROR: gsMode nat | rel\n"); return; }
  const bool rel = gsMode == "rel";
  const TString varTag = rel ? "_gsRelNoFakeSub" : "_gsNatNoFakeSub", refTag = "_csvV2loose_gsAbsNoFakeSub";
  TFile *fF = TFile::Open(fracName), *fL = TFile::Open(looseName), *fCN = TFile::Open(chainBase + refTag + ".root"), *fPP = TFile::Open(ppMC), *fPH = TFile::Open(phMC), *fC[NWP];
  if(!fL || !fCN){ printf("ERROR: %s or the reference chain %s\n", looseName.Data(), (chainBase + refTag).Data()); return; }
  for(int p = 0; p < NWP; p++) fC[p] = TFile::Open(chainBase + Form("_csvV2%s%s.root", wp[p], varTag.Data()));
  if(!fF || !fCN || !fPP || !fPH){ printf("ERROR: inputs\n"); return; }
  for(int p = 0; p < NWP; p++) if(!fC[p]){ printf("ERROR: run the PbPb chain with BJET_PURITY_VARIANT=csvV2_%s%s first\n", wp[p], varTag.Data() + 1); return; }

  const int NW = 4; const double edges[NW+1] = {80., 100., 120., 150., 200.};   // the reported range
  TH1D *hN[NCOL], *hNs[NCOL], *hG[NCOL], *hC[NCOL][NWP];
  printf("\nInclusive b-jet fraction, %% (b jets / inclusive jets), unfolded; CSVv2 purities with eps_b(MC), %s g->bb share; ( ) = / MC gen\n", rel ? "RELATIVE (natural x 1.175)" : "NATURAL");
  for(int s = 0; s < NCOL; s++){
    auto bk = [&](const char *n){ TH1D *h = new TH1D(Form("%s_%d", n, s), "", NW, edges); h->SetDirectory(nullptr); return h; };
    hN[s] = bk("nom"); hNs[s] = bk("nomSys"); hG[s] = bk("gen");
    TH1 *f = (TH1*) fF->Get(Form("h_nom_bOverIncl_%s", sys[s])), *fs = (TH1*) fF->Get(Form("h_statRel_bOverIncl_%s", sys[s])), *fsy = (TH1*) fF->Get(Form("h_sysRel_total_bOverIncl_%s", sys[s]));
    TH1 *bN = (TH1*) fCN->Get(Form("bJetsPerZ_%s", sys[s]));   // REFERENCE chain (today's code, 11-02 fit settings)
    TH1 *fl = (TH1*) fL->Get(Form("h_nom_bOverIncl_%s", sys[s])), *fls = (TH1*) fL->Get(Form("h_statRel_bOverIncl_%s", sys[s]));
    if(!f || !fs || !fsy || !bN || !fl || !fls){ printf("ERROR: %s histograms\n", sys[s]); return; }
    TH1 *bC[NWP]; for(int p = 0; p < NWP; p++){ bC[p] = (TH1*) fC[p]->Get(Form("bJetsPerZ_%s", sys[s])); hC[s][p] = bk(Form("csv%d", p)); }
    printf("  %s\n   window    nominal (stat, sys)    MC gen |", colName[s]); for(int p = 0; p < NWP; p++) printf("   CSVv2>%.2f       ", cut[p]); printf("| nominal/gen\n");
    for(int w = 0; w < NW; w++){
      const double c = 0.5*(edges[w] + edges[w+1]);
      const double v = f->GetBinContent(f->FindBin(c)), vs = fs->GetBinContent(fs->FindBin(c)), vsy = fsy->GetBinContent(fsy->FindBin(c));
      // MC gen b fraction
      double bG = 0., aG = 0.;
      for(int i = slc[s][0]; i <= slc[s][1]; i++){
        TH2 *g = s == 0 ? (TH2*) fPP->Get("h_inclGenJetPt_flavor") : (TH2*) fPH->Get(Form("h_inclGenJetPt_flavor_C%d", i));
        if(!g){ printf("ERROR: gen flavor histogram\n"); return; }
        const int x1 = g->GetXaxis()->FindBin(edges[w] + 1e-6), x2 = g->GetXaxis()->FindBin(edges[w+1] - 1e-6);
        for(int fl : {5, -5, 17}) bG += g->Integral(x1, x2, g->GetYaxis()->FindBin(fl), g->GetYaxis()->FindBin(fl));
        aG += g->Integral(x1, x2, 0, g->GetNbinsY() + 1);
      }
      const double fG = aG > 0. ? bG/aG : 0.;
      hN[s]->SetBinContent(w + 1, 100.*v); hN[s]->SetBinError(w + 1, 100.*v*vs);
      hNs[s]->SetBinContent(w + 1, 100.*v); hNs[s]->SetBinError(w + 1, 100.*v*vsy);
      hG[s]->SetBinContent(w + 1, 100.*fG); hG[s]->SetBinError(w + 1, 0.);
      const int ib = bN->FindBin(c); const double sN = bN->GetBinContent(ib) > 0. ? bN->GetBinError(ib)/bN->GetBinContent(ib) : 0.;
      printf("   %3.0f-%3.0f   %.2f +- %.2f +- %.2f   %.2f   |", edges[w], edges[w+1], 100.*v, 100.*v*vs, 100.*v*vsy, 100.*fG);
      for(int p = 0; p < NWP; p++){
        const double r = bC[p]->GetBinContent(ib)/bN->GetBinContent(ib), sC = bC[p]->GetBinContent(ib) > 0. ? bC[p]->GetBinError(ib)/bC[p]->GetBinContent(ib) : 0.;
        const double vl = fl->GetBinContent(fl->FindBin(c)), vls = fls->GetBinContent(fls->FindBin(c));
        const double fc = vl*r, efc = fc*sqrt(TMath::Max(0., vls*vls - sN*sN + sC*sC));
        hC[s][p]->SetBinContent(w + 1, 100.*fc); hC[s][p]->SetBinError(w + 1, 100.*efc);
        printf("   %.2f +- %.2f (%.2f)", 100.*fc, 100.*efc, fG > 0. ? fc/fG : 0.);
      }
      printf(" | %.2f\n", fG > 0. ? v/fG : 0.);
    }
  }

  TCanvas *cv = new TCanvas("cv", "", 2300, 1100);
  const double lm = 0.06, rm = 0.01, bm = 0.20, tm = 0.08;
  GridPads g = makeGridPads(cv, NCOL, 2, lm, rm, bm, tm);
  const double inner = 1. - bm - tm, yS = bm + 0.40*inner;
  const char *hexWP[NWP] = {okabeHex[5], okabeHex[1], okabeHex[2], okabeHex[6]};
  const int markWP[NWP] = {markFilledSquare, markFilledDiamond, markFilledCircle, 34};
  TLegend *lg = nullptr;
  for(int s = 0; s < NCOL; s++){
    TPad *pt = g.at(s, 0), *pb = g.at(s, 1);
    const double x1 = pt->GetXlowNDC(), x2 = x1 + pt->GetWNDC();
    pt->SetPad(x1, yS, x2, 1.); pt->SetTopMargin(tm/(1. - yS)); pt->SetBottomMargin(0.);
    pb->SetPad(x1, 0., x2, yS); pb->SetBottomMargin(bm/yS); pb->SetTopMargin(0.);
    pt->cd();
    TH1F *fr = gPad->DrawFrame(80., 0., 200., 8.0); g.styleFrame(fr, s, 0, 0.05);
    fr->GetXaxis()->SetLabelSize(0.); fr->GetYaxis()->SetLabelSize(s == 0 ? 0.065 : 0.); fr->GetYaxis()->SetNdivisions(505);
    hNs[s]->SetFillColorAlpha(kGray + 1, 0.45); hNs[s]->SetLineWidth(0); hNs[s]->SetMarkerSize(0); hNs[s]->Draw("E2 SAME");
    styleLine(hG[s], "#8C8C8C", 4); hG[s]->SetLineStyle(7); hG[s]->Draw("HIST SAME");
    styleH(hN[s], hexData, markFilledCircle, 2.4); hN[s]->SetLineWidth(3); hN[s]->Draw("E1 X0 SAME");
    for(int p = 0; p < NWP; p++){ styleH(hC[s][p], hexWP[p], markWP[p], 2.2); hC[s][p]->SetLineWidth(3); hC[s][p]->Draw("E1 X0 SAME"); }
    gPad->RedrawAxis();
    g.text(s, 0, 0.09, colName[s], 0.075, 62);
    if(s == 0){
      cv->cd(); lg = makeLegend(0.06, 0.005, 0.99, 0.09, 0.036); lg->SetNColumns(6);
      lg->AddEntry(hN[s], "#it{p}_{T}^{rel} only (syst.)", "pe");
      for(int p = 0; p < NWP; p++) lg->AddEntry(hC[s][p], Form("CSVv2 > %.2f", cut[p]), "pe");
      lg->AddEntry(hG[s], "MC (gen)", "l");
    }
    pb->cd();
    TH1F *fr2 = gPad->DrawFrame(80., 0.4, 200., 1.8); g.styleFrame(fr2, s, 1, 0.07);
    fr2->GetYaxis()->SetLabelSize(s == 0 ? 0.075 : 0.); fr2->GetXaxis()->SetLabelSize(0.075); fr2->GetYaxis()->SetNdivisions(504); fr2->GetXaxis()->SetTickLength(0.05);
    TLine *u = new TLine(80., 1., 200., 1.); u->SetLineStyle(2); u->SetLineWidth(2); u->Draw();
    TH1D *rs = (TH1D*) hNs[s]->Clone(Form("rs%d", s)); rs->Divide(hG[s]); rs->Draw("E2 SAME");
    TH1D *rn = (TH1D*) hN[s]->Clone(Form("rn%d", s)); rn->Divide(hG[s]); rn->Draw("E1 X0 SAME");
    for(int p = 0; p < NWP; p++){ TH1D *r = (TH1D*) hC[s][p]->Clone(Form("r%d_%d", s, p)); r->Divide(hG[s]); r->Draw("E1 X0 SAME"); }
    gPad->RedrawAxis();
  }
  cv->cd(); lg->Draw();
  TLatex a; a.SetNDC(); a.SetTextFont(42); a.SetTextSize(0.034);
  a.SetTextAlign(31); a.DrawLatex(1. - rm, 0.105, "#it{p}_{T}^{jet} (GeV)");
  a.SetTextAngle(90); a.DrawLatex(0.016, 1. - tm, "b jets / inclusive jets (%)"); a.DrawLatex(0.016, yS - 0.01, "/ MC gen");
  g.cmsLabel(cv, "Internal", rel ? "5.02 TeV,  unfolded,  CSVv2 purities with #varepsilon_{b}^{MC},  g#rightarrowb#bar{b} natural #times 1.175" : "5.02 TeV,  unfolded,  CSVv2 purities with #varepsilon_{b}^{MC},  natural g#rightarrowb#bar{b}", 1.2);
  const TString out = repo + "/figures/bPurity/PFJets_PbPb/csvV2/bJetFraction_allWPs_vsGen_" + (rel ? "gsRel" : "gsNat") + ".pdf";
  savePdfTight(cv, out);
  printf("\nfigure %s\n", out.Data());
}
