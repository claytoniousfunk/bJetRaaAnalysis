// b purity of all muon-tagged jets from the CSVv2-cut ptRel fit as a function of the UPPER EDGE of the ptRel fit
// range, pp and the four PbPb classes in a 1x5 row, one series per jet-pT window 80-200 GeV (2026-11-12, user: "make
// a slide showing the extracted b-purity as a function of fit upper bound for each system").
//
// Same fit as the nominal (fitPtRelCSVv2Cut_lowPt_PF.C, included: same windows, templates, fake-pair subtraction,
// likelihood): P = P_tag f_pass / eps_b(MC). Each window is built once and refitted with the fit range 0-x GeV,
// x from 1.0 to 5.0 GeV in steps of the ptRel bin width (0.2 GeV nominal, BJET_PTREL_BIN). The templates stay
// normalized over 0-5 GeV and the expectation is scaled to the in-range data, so f_b is the b fraction of the
// whole 0-5 GeV sample at every x (as the 2026-11-12 fit 0-2 GeV grids). Band = the fit's Hesse error; the
// points of one window are strongly correlated (nested data).
//
// Figure: rows = jet-pT windows, columns = pp and the classes; gray band = the nominal fit (0-5 GeV) and its error.
// Output: rootFiles/bPurityResults/purityVsFitMax_CSVv2_PF_wp<cut><fitEngineTag>.root (g_pur_<sys>_w<w>)
//         figures/bPurity/PFJets_PbPb/csvV2/fitMaxScan/purityVsFitMax_wp<cut><fitEngineTag>.pdf
// Usage, from src/plots/bPurity/:  root -l -b -q 'plotPurityVsFitMax_CSVv2_PF.C(0.54)'
#include "fitPtRelCSVv2Cut_lowPt_PF.C"
#include "TGraphErrors.h"

void plotPurityVsFitMax_CSVv2_PF(double wp = 0.54, double xMin = 1.0){
  using namespace plow; using namespace pcut;
  setCats(Form("cut%.2f", wp));
  setJetCollection("PFJets"); initPlotStyle();
  TFile *fDpp = TFile::Open(Form("%s/%s", repo, dataName)), *fMpp = TFile::Open(Form("%s/%s", repo, mcName)), *fDpb = TFile::Open(Form("%s/%s", repo, dataPbPb));
  for(int s = 0; s < NS; s++) fS[s] = TFile::Open(Form("%s/%s", repo, Form(phFmt, sName[s])));
  if(!fDpp || !fMpp || !fDpb || !fS[0] || !fS[1] || !fS[2]){ printf("ERROR: inputs\n"); return; }
  const Model &M1 = models[0];
  const int NSYS = 5; const char *sysTag[NSYS] = {"pp", "C4", "C3", "C2", "C1"}, *sysName[NSYS] = {"pp", "PbPb 50-80%", "PbPb 30-50%", "PbPb 10-30%", "PbPb 0-10%"};
  const int sysCls[NSYS] = {-1, 3, 2, 1, 0};
  const int NW = 4; const double wLo[NW] = {80., 100., 120., 150.}, wHi[NW] = {100., 120., 150., 200.};
  const int nMin = (int)(xMin/ptRelBW + 0.5), nX = nPR - nMin + 1;
  if(nMin < 2){ printf("ERROR: xMin too small\n"); return; }

  TGraphErrors *gP[NSYS][NW];
  for(int s = 0; s < NSYS; s++){
    printf("\n==== %s, CSVv2 > %.2f: all-jet b purity vs fit upper edge (GeV)\n  window  ", sysName[s], wp);
    for(int n = nMin; n <= nPR; n++) if((n - nMin) % 2 == 0 || n == nPR) printf("  %6.1f      ", n*ptRelBW);
    printf("\n");
    for(int w = 0; w < NW; w++){
      Win X; double nB = 0., nL = 0.;
      if(s == 0){ if(!buildPP(fDpp, fMpp, wLo[w], wHi[w], X)) return; }
      else if(!buildPb(fDpb, sysCls[s], wLo[w], wHi[w], X, nB, nL)) return;
      Win P = passWin(X);
      const double fPass = P.nData/X.nData, eB = X.t[0].eps[1], k = fPass/eB;
      gP[s][w] = new TGraphErrors(nX); gP[s][w]->SetName(Form("g_pur_%s_w%d", sysTag[s], w));
      gP[s][w]->SetTitle(Form("%s %.0f-%.0f GeV", sysName[s], wLo[w], wHi[w]));
      printf("  %3.0f-%3.0f", wLo[w], wHi[w]);
      for(int n = nMin; n <= nPR; n++){
        nFit = n;
        Result r = fitWin(M1, P, P.d);
        gP[s][w]->SetPoint(n - nMin, n*ptRelBW, r.pur*k); gP[s][w]->SetPointError(n - nMin, 0., r.epur*k);
        if((n - nMin) % 2 == 0 || n == nPR) printf("  %.3f+-%.3f", r.pur*k, r.epur*k);
      }
      printf("\n");
    }
  }
  const TString tag = TString::Format("wp%s", TString::Format("%.2f", wp).ReplaceAll(".", "p").Data()) + fitEngineTag();
  {
    TFile *fo = TFile::Open(Form("%s/rootFiles/bPurityResults/purityVsFitMax_CSVv2_PF_%s.root", repo, tag.Data()), "RECREATE");
    for(int s = 0; s < NSYS; s++) for(int w = 0; w < NW; w++) gP[s][w]->Write();
    TNamed info("info", Form("all-jet b purity P_tag f_pass / eps_b(MC) vs ptRel fit upper edge, CSVv2 > %.2f, %g GeV bins. pp: %s / %s; PbPb: %s / %s", wp, ptRelBW, dataName, mcName, dataPbPb, phFmt));
    info.Write(); fo->Close();
  }

  // ---- figure: rows = jet-pT windows (80-100 top), columns = pp then PbPb peripheral to central; gray band = the
  //      nominal fit (0-5 GeV) with its error
  TCanvas *cv = new TCanvas("cvFM", "", 2300, 1750);
  GridPads g = makeGridPads(cv, NSYS, NW, 0.065, 0.01, 0.085, 0.075);
  const double x0 = xMin - 0.3, x1 = 5.3, yHi = 1.05;
  TGraphErrors *legP = nullptr; TBox *legB = nullptr;
  for(int w = 0; w < NW; w++) for(int s = 0; s < NSYS; s++){
    g.at(s, w)->cd();
    TH1F *fr = gPad->DrawFrame(x0, 0., x1, yHi); g.styleFrame(fr, s, w, 0.055);
    fr->GetXaxis()->SetLabelFont(43); fr->GetXaxis()->SetLabelSize(w == NW - 1 ? 36 : 0);
    fr->GetYaxis()->SetLabelFont(43); fr->GetYaxis()->SetLabelSize(s == 0 ? 36 : 0);
    fr->GetYaxis()->SetNdivisions(505); fr->GetXaxis()->SetNdivisions(505);
    TGraphErrors *p = gP[s][w]; const int iN = p->GetN() - 1;
    const double vN = p->GetY()[iN], eN = p->GetEY()[iN];
    TBox *bx = new TBox(x0, TMath::Max(0., vN - eN), x1, TMath::Min(yHi, vN + eN)); bx->SetFillColorAlpha(kGray + 1, 0.40); bx->SetLineWidth(0); bx->Draw();
    TLine *hl = new TLine(x0, vN, x1, vN); hl->SetLineColor(kGray + 2); hl->SetLineWidth(2); hl->Draw();
    p->SetLineColor(TColor::GetColor(hexData)); p->SetMarkerColor(TColor::GetColor(hexData)); p->SetLineWidth(3);
    p->SetMarkerStyle(markFilledCircle); p->SetMarkerSize(2.4); p->Draw("PZ SAME");
    gPad->RedrawAxis();
    TLatex la; la.SetNDC(); la.SetTextAlign(13);   // pixel fonts: every pad's text the same size
    const double tx = g.frameLeft(s) + 0.05, ty = g.frameTop(w) - 0.05;
    if(w == 0){ la.SetTextFont(63); la.SetTextSize(40); la.DrawLatex(tx, ty, sysName[s]); }
    if(s == 0){ la.SetTextFont(43); la.SetTextSize(36); la.DrawLatex(tx, w == 0 ? ty - 0.14 : ty, Form("%.0f < #it{p}_{T}^{jet} < %.0f GeV", wLo[w], wHi[w])); }
    if(s == 0 && w == NW - 1){ legP = p; legB = bx; }
  }
  g.at(0, NW - 1)->cd();   // legend inside the bottom-left (pp) panel, between its label and the points
  { const double fL = gPad->GetLeftMargin(), fW = 1. - fL - gPad->GetRightMargin(), fB = gPad->GetBottomMargin(), fH = 1. - fB - gPad->GetTopMargin();
    TLegend *lg = new TLegend(fL + 0.05*fW, fB + 0.54*fH, fL + 0.95*fW, fB + 0.78*fH); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextFont(43); lg->SetTextSize(34);
    lg->AddEntry(legP, "fit 0 - x GeV", "pe"); lg->AddEntry(legB, "nominal, fit 0-5 GeV", "f"); lg->Draw(); }
  g.titles(cv, "upper edge x of the #it{p}_{T}^{rel} fit range (GeV)", "b purity of muon-tagged jets", 0.030, 0.016, 0.018);
  g.cmsLabel(cv, "Internal", Form("pp, PbPb (5.02 TeV),  CSVv2 > %.2f", wp), 0.75);
  const TString outDir = Form("%s/figures/bPurity/PFJets_PbPb/csvV2/fitMaxScan/", repo); gSystem->mkdir(outDir, true);
  savePdfTight(cv, outDir + "purityVsFitMax_" + tag + ".pdf");
  printf("\nfigure %spurityVsFitMax_%s.pdf\n", outDir.Data(), tag.Data());
}
