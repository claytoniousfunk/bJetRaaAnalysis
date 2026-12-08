// b purity of all muon-tagged jets from the CSVv2-cut ptRel fit for three ptRel TEMPLATE BIN WIDTHS, 0.1 / 0.2
// (nominal since 2026-11-12) / 0.5 GeV, pp and the four PbPb classes in a 1x5 row, purity on top and width / 0.2 GeV
// below (2026-11-12, user: "run a comparison on how the template binning (0.1, 0.2, 0.5 GeV-wide bins) effects the
// extracted b-purity for each system").
//
// Same fit as the nominal (fitPtRelCSVv2Cut_lowPt_PF.C, included: same windows, templates, fake-pair subtraction,
// likelihood, fit 0-5 GeV): P = P_tag f_pass / eps_b(MC). The bin width is the global ptRelBW / nPR of
// fitPtRelCSVv2_2D_pp_PF.C, set here at run time (the BJET_PTREL_BIN environment is ignored) and every window is
// rebuilt from the scans' 0.1 GeV bins at each width. f_pass and eps_b are totals over 0-5 GeV, so only P_tag
// changes. Error bars = the fit's Hesse error; the ratio carries none (same data at every width).
//
// Output: rootFiles/bPurityResults/purityVsBinWidth_CSVv2_PF_wp<cut>.root (h_pur_<sys>_bw<0p1|0p2|0p5>)
//         figures/bPurity/PFJets_PbPb/csvV2/binWidth/purityVsBinWidth_wp<cut>.pdf
// Usage, from src/plots/bPurity/:  root -l -b -q 'plotPurityVsBinWidth_CSVv2_PF.C(0.54)'
#include "fitPtRelCSVv2Cut_lowPt_PF.C"
#include "../../../headers/plotting/gridPads.h"

void plotPurityVsBinWidth_CSVv2_PF(double wp = 0.54){
  using namespace plow; using namespace pcut;
  setCats(Form("cut%.2f", wp));
  setJetCollection("PFJets"); initPlotStyle();
  TFile *fDpp = TFile::Open(Form("%s/%s", repo, dataName)), *fMpp = TFile::Open(Form("%s/%s", repo, mcName)), *fDpb = TFile::Open(Form("%s/%s", repo, dataPbPb));
  for(int s = 0; s < NS; s++) fS[s] = TFile::Open(Form("%s/%s", repo, Form(phFmt, sName[s])));
  if(!fDpp || !fMpp || !fDpb || !fS[0] || !fS[1] || !fS[2]){ printf("ERROR: inputs\n"); return; }
  const Model &M1 = models[0];
  const int NSYS = 5; const char *sysTag[NSYS] = {"pp", "C4", "C3", "C2", "C1"}, *sysName[NSYS] = {"pp", "50-80%", "30-50%", "10-30%", "0-10%"};
  const int sysCls[NSYS] = {-1, 3, 2, 1, 0};
  const int NWB = 5; const double edges[NWB + 1] = {80., 100., 120., 150., 200., 300.};
  const int NB = 3; const double bw[NB] = {0.2, 0.1, 0.5};   // 0 = nominal, the ratio's reference
  const char *bHex[NB] = {hexData, okabeHex[6], okabeHex[5]};
  const int bMark[NB] = {markOpenCircle, markFilledSquare, markFilledDiamond};   // open nominal on top, so a coinciding width shows inside it
  const double bSize[NB] = {3.0, 2.0, 2.8};

  TH1D *hP[NB][NSYS], *hR[NB][NSYS]; double dev[NB][NSYS][NWB];
  for(int b = 0; b < NB; b++){
    ptRelBW = bw[b]; nPR = TMath::Nint(5./ptRelBW); nFit = nPR;
    for(int s = 0; s < NSYS; s++){
      hP[b][s] = new TH1D(Form("h_pur_%s_bw%s", sysTag[s], TString::Format("%g", bw[b]).ReplaceAll(".", "p").Data()), "", NWB, edges); hP[b][s]->SetDirectory(nullptr);
      for(int w = 0; w < NWB; w++){
        Win X; double nB = 0., nL = 0.;
        if(s == 0){ if(!buildPP(fDpp, fMpp, edges[w], edges[w+1], X)) return; }
        else if(!buildPb(fDpb, sysCls[s], edges[w], edges[w+1], X, nB, nL)) return;
        Win P = passWin(X);
        const double k = (P.nData/X.nData)/X.t[0].eps[1];
        Result r = fitWin(M1, P, P.d);
        hP[b][s]->SetBinContent(w + 1, r.pur*k); hP[b][s]->SetBinError(w + 1, r.epur*k);
        dev[b][s][w] = r.ndf > 0 ? r.dev/r.ndf : 0.;
      }
    }
  }
  ptRelBW = 0.2; nPR = 25; nFit = nPR;
  for(int b = 0; b < NB; b++) for(int s = 0; s < NSYS; s++){
    hR[b][s] = (TH1D*) hP[b][s]->Clone(Form("rat_%d_%d", b, s)); hR[b][s]->SetDirectory(nullptr);
    for(int w = 1; w <= NWB; w++){ const double d = hP[0][s]->GetBinContent(w);
      hR[b][s]->SetBinContent(w, d > 0. ? hP[b][s]->GetBinContent(w)/d : 0.); hR[b][s]->SetBinError(w, 0.); }
  }

  printf("\nb purity of all muon-tagged jets, CSVv2 > %.2f, fit 0-5 GeV (stat.; tagged-fit deviance / ndf)\n%-8s", wp, "");
  for(int w = 0; w < NWB; w++) printf("   %3.0f-%3.0f GeV            ", edges[w], edges[w+1]); printf("\n");
  for(int s = 0; s < NSYS; s++) for(int b = 0; b < NB; b++){
    printf("%-8s", b == 0 ? sysName[s] : "");
    for(int w = 1; w <= NWB; w++) printf("   %.3f +- %.3f (%4.1f)  ", hP[b][s]->GetBinContent(w), hP[b][s]->GetBinError(w), dev[b][s][w-1]);
    printf("  %g GeV\n", bw[b]);
  }

  const TString tag = TString::Format("wp%s", TString::Format("%.2f", wp).ReplaceAll(".", "p").Data());
  {
    TFile *fo = TFile::Open(Form("%s/rootFiles/bPurityResults/purityVsBinWidth_CSVv2_PF_%s.root", repo, tag.Data()), "RECREATE");
    for(int b = 0; b < NB; b++) for(int s = 0; s < NSYS; s++) hP[b][s]->Write();
    TNamed info("info", Form("all-jet b purity P_tag f_pass / eps_b(MC), CSVv2 > %.2f, fit 0-5 GeV, ptRel bins 0.2 / 0.1 / 0.5 GeV. pp: %s / %s; PbPb: %s / %s", wp, dataName, mcName, dataPbPb, phFmt));
    info.Write(); fo->Close();
  }

  // ---- figure: layout of plotPurity_fitVariations_PF.C
  const double ptLo = edges[0], ptHi = edges[NWB], yLo = 0., yHi = 1.0, rLo = 0.7, rHi = 1.3;
  TCanvas *cv = new TCanvas("cvBW", "", 2300, 1000);
  GridPads g = makeGridPads(cv, NSYS, 2, 0.055, 0.01, 0.12, 0.075);
  const double split = g.bm + 0.33*(1. - g.bm - g.tm);   // ratio row half the height of the purity row
  for(int s = 0; s < NSYS; s++){
    TPad *t = g.at(s, 0), *bp = g.at(s, 1); double x1, y1, x2, y2;
    t->GetPadPar(x1, y1, x2, y2); t->SetPad(x1, split, x2, y2); t->SetTopMargin(g.tm/(1. - split));
    bp->GetPadPar(x1, y1, x2, y2); bp->SetPad(x1, 0., x2, split); bp->SetBottomMargin(g.bm/split);
  }
  const double fs = 0.055;
  for(int s = 0; s < NSYS; s++){
    g.at(s, 0)->cd();
    TH1F *fr = gPad->DrawFrame(ptLo, yLo, ptHi, yHi); g.styleFrame(fr, s, 0, fs);
    fr->GetYaxis()->SetLabelFont(43); fr->GetYaxis()->SetLabelSize(s == 0 ? 34 : 0);
    fr->GetYaxis()->ChangeLabel(1, -1, 0.);
    for(int b = NB - 1; b >= 0; b--){ styleH(hP[b][s], bHex[b], bMark[b], bSize[b]); hP[b][s]->SetLineWidth(3); hP[b][s]->Draw("E1 X0 SAME"); }
    gPad->RedrawAxis();
    g.text(s, 0, 0.10, sysName[s], 0.065, 62);
    if(s == 0){
      const double fL = gPad->GetLeftMargin(), fW = 1. - fL - gPad->GetRightMargin(), fT = 1. - gPad->GetTopMargin();
      TLegend *lg = new TLegend(fL + 0.04*fW, fT - 0.40, fL + fW, fT - 0.15);
      lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextFont(43); lg->SetTextSize(34);
      for(int b : {1, 0, 2}) lg->AddEntry(hP[b][s], Form("%g GeV bins", bw[b]), "pe");
      lg->Draw();
    }
    g.at(s, 1)->cd();
    TH1F *fb = gPad->DrawFrame(ptLo, rLo, ptHi, rHi); g.styleFrame(fb, s, 1, fs);
    fb->GetXaxis()->SetLabelFont(43); fb->GetXaxis()->SetLabelSize(34);
    fb->GetYaxis()->SetLabelFont(43); fb->GetYaxis()->SetLabelSize(s == 0 ? 34 : 0);
    fb->GetYaxis()->SetNdivisions(504); fb->GetXaxis()->SetTickLength(0.03*0.67/0.33);
    TLine *one = new TLine(ptLo, 1., ptHi, 1.); one->SetLineStyle(2); one->SetLineColor(kGray + 2); one->SetLineWidth(2); one->Draw();
    for(int b = 1; b < NB; b++){
      styleH(hR[b][s], bHex[b], bMark[b], bSize[b]); hR[b][s]->Draw("P X0 SAME");
      for(int w = 1; w <= NWB; w++){ const double r = hR[b][s]->GetBinContent(w);
        if(r <= rHi && (r >= rLo || hP[0][s]->GetBinContent(w) <= 0.)) continue;
        printf("NOTE: %g GeV %s %.0f-%.0f GeV ratio %.2f is off scale (not drawn)\n", bw[b], sysName[s], edges[w-1], edges[w], r); }
    }
    gPad->RedrawAxis();
  }
  cv->cd();
  { TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.040); t.SetTextAlign(21);
    t.DrawLatex(g.lm + (1. - g.lm - g.rm)/2., 0.018, "#it{p}_{T}^{jet} (GeV)");
    t.SetTextAngle(90);
    t.DrawLatex(0.016, split + 0.5*(1. - g.tm - split), "b purity of muon-tagged jets");
    t.SetTextSize(0.028); t.DrawLatex(0.016, g.bm + 0.5*(split - g.bm), "ratio to 0.2 GeV"); }
  g.cmsLabel(cv, "Internal", Form("pp, PbPb (5.02 TeV)   CSVv2 > %.2f", wp), 1.0);
  const TString outDir = Form("%s/figures/bPurity/PFJets_PbPb/csvV2/binWidth/", repo); gSystem->mkdir(outDir, true);
  savePdfTight(cv, outDir + "purityVsBinWidth_" + tag + ".pdf");
  printf("\nfigure %spurityVsBinWidth_%s.pdf\n", outDir.Data(), tag.Data());
}
