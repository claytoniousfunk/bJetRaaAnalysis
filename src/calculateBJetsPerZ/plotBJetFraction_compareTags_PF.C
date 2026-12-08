// Inclusive b-jet fraction (b jets / inclusive jets, %), UNFOLDED, from two b-jet results files (fileTags), pp and
// the four PbPb classes peripheral to central, against the MC gen b fraction (2026-11-11, user: "rerun the chain
// (full systematics, medium working point) with the new b-jet unfolding spectrum. Show me the inclusive b-jet
// fraction"). Copy of src/plots/bPurity/studyCSVv2BJetFraction_PF.C (MC gen fraction, layout), changed:
//   data      h_nom_bOverIncl_<sys> of bJetsPerZSys_PF_MBcaloMatched_JEUppCorr<tag>.root for each tag directly,
//             no rescaling: tag A drawn filled with its systematic band, tag B open markers (stat. only)
//   band      h_sysRel_total_bOverIncl (+) h_normRel_total_bOverIncl in quadrature (the fraction has no
//             normalization box: N_Z cancels, the tagging-muon efficiency does not)
//   lower     each tag / MC gen
//   legend    inside the pp panel
// MC gen: b (flavor creation + g->bb) / all gen jets, h_inclGenJetPt_flavor of the 2026-10-24 PYTHIA scan (pp)
// and h_inclGenJetPt_flavor_C<i> of the 2026-10-26 PYTHIA+HYDJET DiJet pThat-30 scan over the class's slices.
// Default: A = CSVv2 medium nominal with the 2026-11-12 anaMuTag pp response (_ppResp1112), B = the same code and
// inputs with the February pp response (11-11 _nIterRef reference).
// Figure: figures/bPurity/PFJets_PbPb/csvV2/bJetFraction<outTag>.pdf
// Usage, from src/calculateBJetsPerZ/:  root -l -b -q plotBJetFraction_compareTags_PF.C
// 2D-fit purity vs the CSVv2-loose nominal (2026-11-12, user: "make inclusive b-jet fraction with the 2d fit"):
//   root -l -b -q 'plotBJetFraction_compareTags_PF.C("_noFlatJEU_fakeGeoOnly_csvV2loose_noRecoFloor_normSep_noStitch",
//     "_noFlatJEU_fakeGeoOnly_csvV2loose_2DHF_noRecoFloor_normSep_noStitch","CSVv2 > 0.54","2D fit","_loose_2DvsNominal","5.02 TeV,  unfolded")'
#include "TH2.h"
#include "TCanvas.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TLine.h"
#include "../../headers/plotting/plotStyle.h"
#include "../../headers/plotting/gridPads.h"

void plotBJetFraction_compareTags_PF(
    const char *tagA = "_noFlatJEU_fakeGeoOnly_csvV2medium_ppResp1112_noRecoFloor_normSep_noStitch",
    const char *tagB = "_noFlatJEU_fakeGeoOnly_csvV2medium_nIterRef_noRecoFloor_normSep_noStitch",
    const char *labA = "new pp response",
    const char *labB = "Feb. pp response",
    const char *outTag = "_medium_ppResp1112_vsFebResp",
    const char *hdr = "5.02 TeV,  unfolded,  CSVv2 > 0.84 purity"){   // header text (2026-11-12: argument, default = the old fixed text)
  initPlotStyle();
  const TString repo = "/home/clayton/Analysis/code/bJetRaaAnalysis";
  const TString base = repo + "/rootFiles/systematics/bJetsPerZSys_PF_MBcaloMatched_JEUppCorr";
  const TString ppMC = repo + "/rootFiles/scanningOuput/PYTHIA/PYTHIA_DiJet_manualJEC_pThat-15_mu12_pTmu-15to999_tight_vzReweight_jetTrkMaxFilter_removeHYDJETjet0p35CutOnGen_WDecayFilter_axisSmearScan_genMuTagFix_2026-10-24.root";
  const TString phMC = repo + "/rootFiles/scanningOuput/PYTHIAHYDJET/PYTHIAHYDJET_manualJEC_DiJet_pThat-30_mu12_pTmu-15to999_tight_vzReweight_hiBinShift-10_jetTrkMaxFilter_doPThatCorrelationFilterTight_removeUnmatchedJets_WDecayFilter_genMuTagFix_2026-10-26_ultraFineCentBins.root";
  const int NCOL = 5; const char *colName[NCOL] = {"pp", "50-80%", "30-50%", "10-30%", "0-10%"}, *sys[NCOL] = {"pp", "C4", "C3", "C2", "C1"};
  const int slc[NCOL][2] = {{0, 0}, {11, 16}, {7, 10}, {3, 6}, {1, 2}};
  TFile *fA = TFile::Open(base + tagA + ".root"), *fB = TFile::Open(base + tagB + ".root"), *fPP = TFile::Open(ppMC), *fPH = TFile::Open(phMC);
  if(!fA || !fB || !fPP || !fPH){ printf("ERROR: inputs\n"); return; }

  const int NW = 4; const double edges[NW+1] = {80., 100., 120., 150., 200.};   // the reported range
  TH1D *hA[NCOL], *hAs[NCOL], *hB[NCOL], *hG[NCOL];
  printf("\nInclusive b-jet fraction, %% (b jets / inclusive jets), unfolded\n  A = %s (%s)\n  B = %s (%s)\n", labA, tagA, labB, tagB);
  for(int s = 0; s < NCOL; s++){
    auto bk = [&](const char *n){ TH1D *h = new TH1D(Form("%s_%d", n, s), "", NW, edges); h->SetDirectory(nullptr); return h; };
    hA[s] = bk("A"); hAs[s] = bk("Asys"); hB[s] = bk("B"); hG[s] = bk("gen");
    TH1 *a = (TH1*) fA->Get(Form("h_nom_bOverIncl_%s", sys[s])), *as = (TH1*) fA->Get(Form("h_statRel_bOverIncl_%s", sys[s])),
        *ay = (TH1*) fA->Get(Form("h_sysRel_total_bOverIncl_%s", sys[s])), *an = (TH1*) fA->Get(Form("h_normRel_total_bOverIncl_%s", sys[s])),
        *b = (TH1*) fB->Get(Form("h_nom_bOverIncl_%s", sys[s])), *bs = (TH1*) fB->Get(Form("h_statRel_bOverIncl_%s", sys[s])),
        *by = (TH1*) fB->Get(Form("h_sysRel_total_bOverIncl_%s", sys[s]));
    if(!a || !as || !ay || !b || !bs || !by){ printf("ERROR: %s histograms\n", sys[s]); return; }
    printf("  %s\n   window      A (stat, syst, of which norm.)    B (stat, syst)        A/B    MC gen   A/gen  B/gen\n", colName[s]);
    for(int w = 0; w < NW; w++){
      const double c = 0.5*(edges[w] + edges[w+1]);
      auto at = [c](TH1 *h){ return h ? h->GetBinContent(h->FindBin(c)) : 0.; };
      const double va = at(a), vb = at(b), sa = at(as), sb = at(bs), ya = at(ay), na = at(an), yb = at(by);
      double bG = 0., aG = 0.;
      for(int i = slc[s][0]; i <= slc[s][1]; i++){
        TH2 *g = s == 0 ? (TH2*) fPP->Get("h_inclGenJetPt_flavor") : (TH2*) fPH->Get(Form("h_inclGenJetPt_flavor_C%d", i));
        if(!g){ printf("ERROR: gen flavor histogram\n"); return; }
        const int x1 = g->GetXaxis()->FindBin(edges[w] + 1e-6), x2 = g->GetXaxis()->FindBin(edges[w+1] - 1e-6);
        for(int fl : {5, -5, 17}) bG += g->Integral(x1, x2, g->GetYaxis()->FindBin(fl), g->GetYaxis()->FindBin(fl));
        aG += g->Integral(x1, x2, 0, g->GetNbinsY() + 1);
      }
      const double fG = aG > 0. ? 100.*bG/aG : 0., yt = std::sqrt(ya*ya + na*na);
      hA[s]->SetBinContent(w + 1, 100.*va); hA[s]->SetBinError(w + 1, 100.*va*sa);
      hAs[s]->SetBinContent(w + 1, 100.*va); hAs[s]->SetBinError(w + 1, 100.*va*yt);
      hB[s]->SetBinContent(w + 1, 100.*vb); hB[s]->SetBinError(w + 1, 100.*vb*sb);
      hG[s]->SetBinContent(w + 1, fG); hG[s]->SetBinError(w + 1, 0.);
      printf("   %3.0f-%3.0f   %.2f +- %.2f +- %.2f (%.2f)        %.2f +- %.2f +- %.2f   %.3f   %.2f    %.2f   %.2f\n", edges[w], edges[w+1],
             100.*va, 100.*va*sa, 100.*va*yt, 100.*va*na, 100.*vb, 100.*vb*sb, 100.*vb*yb, vb > 0. ? va/vb : 0., fG, fG > 0. ? 100.*va/fG : 0., fG > 0. ? 100.*vb/fG : 0.);
    }
  }

  TCanvas *cv = new TCanvas("cv", "", 2300, 1200);
  const double lm = 0.06, rm = 0.01, bm = 0.12, tm = 0.08;
  GridPads g = makeGridPads(cv, NCOL, 2, lm, rm, bm, tm);
  const double inner = 1. - bm - tm, yS = bm + 0.40*inner;
  const int cA = TColor::GetColor(hexData), cB = TColor::GetColor(okabeHex[6]);
  double ymax = 0.; for(int s = 0; s < NCOL; s++) for(int w = 1; w <= NW; w++) ymax = std::max(ymax, hAs[s]->GetBinContent(w) + hAs[s]->GetBinError(w));
  for(int s = 0; s < NCOL; s++){
    TPad *pt = g.at(s, 0), *pb = g.at(s, 1);
    const double x1 = pt->GetXlowNDC(), x2 = x1 + pt->GetWNDC();
    pt->SetPad(x1, yS, x2, 1.); pt->SetTopMargin(tm/(1. - yS)); pt->SetBottomMargin(0.);
    pb->SetPad(x1, 0., x2, yS); pb->SetBottomMargin(bm/yS); pb->SetTopMargin(0.);
    pt->cd();
    TH1F *fr = gPad->DrawFrame(80., 0., 200., 1.55*ymax); g.styleFrame(fr, s, 0, 0.05);
    fr->GetXaxis()->SetLabelSize(0.); fr->GetYaxis()->SetLabelSize(s == 0 ? 0.065 : 0.); fr->GetYaxis()->SetNdivisions(505);
    hAs[s]->SetFillColorAlpha(kGray + 1, 0.45); hAs[s]->SetLineWidth(0); hAs[s]->SetMarkerSize(0); hAs[s]->Draw("E2 SAME");
    styleLine(hG[s], "#8C8C8C", 4); hG[s]->SetLineStyle(7); hG[s]->Draw("HIST SAME");
    styleH(hB[s], okabeHex[6], markOpenSquare, 2.4); hB[s]->SetLineWidth(3); hB[s]->Draw("E1 X0 SAME");
    styleH(hA[s], hexData, markFilledCircle, 2.4); hA[s]->SetLineWidth(3); hA[s]->Draw("E1 X0 SAME");
    gPad->RedrawAxis();
    g.text(s, 0, 0.09, colName[s], 0.075, 62);
    if(s == 0){
      TLegend *lg = makeLegend(0.16, 0.45, 0.99, 0.69, 0.054);
      lg->AddEntry(hA[s], Form("%s (syst.)", labA), "pe"); lg->AddEntry(hB[s], labB, "pe"); lg->AddEntry(hG[s], "MC (gen)", "l");
      lg->Draw();
    }
    pb->cd();
    TH1F *fr2 = gPad->DrawFrame(80., 0.4, 200., 1.8); g.styleFrame(fr2, s, 1, 0.07);
    fr2->GetYaxis()->SetLabelSize(s == 0 ? 0.075 : 0.); fr2->GetXaxis()->SetLabelSize(0.075); fr2->GetYaxis()->SetNdivisions(504); fr2->GetXaxis()->SetTickLength(0.05);
    TLine *u = new TLine(80., 1., 200., 1.); u->SetLineStyle(2); u->SetLineWidth(2); u->Draw();
    TH1D *rs = (TH1D*) hAs[s]->Clone(Form("rs%d", s)); rs->Divide(hG[s]); rs->Draw("E2 SAME");
    TH1D *rb = (TH1D*) hB[s]->Clone(Form("rb%d", s)); rb->Divide(hG[s]); rb->Draw("E1 X0 SAME");
    TH1D *ra = (TH1D*) hA[s]->Clone(Form("ra%d", s)); ra->Divide(hG[s]); ra->Draw("E1 X0 SAME");
    gPad->RedrawAxis();
  }
  (void) cA; (void) cB;
  cv->cd();
  TLatex a; a.SetNDC(); a.SetTextFont(42); a.SetTextSize(0.034);
  a.SetTextAlign(31); a.DrawLatex(1. - rm, 0.015, "#it{p}_{T}^{jet} (GeV)");
  a.SetTextAngle(90); a.DrawLatex(0.016, 1. - tm, "b jets / inclusive jets (%)"); a.DrawLatex(0.016, yS - 0.01, "/ MC gen");
  g.cmsLabel(cv, "Internal", hdr, 1.2);
  const TString out = repo + "/figures/bPurity/PFJets_PbPb/csvV2/bJetFraction" + outTag + ".pdf";
  savePdfTight(cv, out);
  printf("\nfigure %s\n", out.Data());
}
