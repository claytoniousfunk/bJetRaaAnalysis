// pp PF b purity on the MU5 scans with the CSVv2 b-tag efficiency taken from DATA instead of PYTHIA
// (2026-10-29, user: "what does it look like if we use the efficiency derived from data?").
// Same fits as plotCSVv2TagUntag_oneWP_PF.C (pp column), on the inputs of fitPtRelCSVv2Cut_pp_PF_mu5.C:
// per working point and jet-pT window, separate ptRel fits (0-fitMax GeV, b vs light + c at PYTHIA's c
// share) to the TAGGED (CSVv2 > wp) and UNTAGGED (CSVv2 < wp, incl. no discriminant) jets give
//   eps_b(data) = f_b^tag N^tag / (f_b^tag N^tag + f_b^untag N^untag)
//   P(eps_b data) = P_tag f_pass / eps_b(data) = (f_b^tag N^tag + f_b^untag N^untag) / N
// shown against P(eps_b MC) = P_tag f_pass / eps_b(PYTHIA) (the nominal formula), the ptRel-only fit of
// all jets, and the PYTHIA truth b fraction. Open markers: either fit with deviance / ndf > 2.5 or a
// purity at a limit (as plotCSVv2TagUntag_oneWP_PF.C).
// Output: rootFiles/bPurityResults/csvV2PurityDataEff_PF_pp_fit<max>_mu5.root
// Figure: figures/bPurity/PFJets_pp/csvV2_2D/purityDataEff_fit<max>_mu5.pdf
// Usage, from src/plots/bPurity/:  root -l -b -q 'plotCSVv2PurityDataEff_pp_PF_mu5.C(5.0)'
#include "plotPtRelCSVv2Cut_fitGrid_PF.C"

namespace pde {
using namespace p2d;
// all jets of a fail / pass split as one category (the ptRel-only fit of all jets)
Win allWin(const Win &T, const Win &U){
  Win A = T;
  for(int j = 0; j < nPR; j++){ A.d[0][j] += U.d[0][j]; for(int F = 0; F < NF; F++){ A.t[F].n[0][j] += U.t[F].n[0][j]; A.t[F].e2[0][j] += U.t[F].e2[0][j]; } }
  for(int F = 0; F < NF; F++) A.t[F].tot += U.t[F].tot;
  A.nData += U.nData;
  A.truthB = A.t[0].tot/(A.t[0].tot + A.t[1].tot + A.t[2].tot);
  A.rc = A.t[1].tot/(A.t[1].tot + A.t[2].tot);
  return A;
}
} // namespace pde

void plotCSVv2PurityDataEff_pp_PF_mu5(double fitMax = 5.0){
  using namespace fgrid; using namespace plow; using namespace pcut; using namespace pde;
  dataName = "rootFiles/scanningOuput/pp/pp_SingleMuon_manualJEC_mu5_pTmu-7to15_hybridSoft_deltaR-40_jetTrkMaxFilter_WDecayFilter_mu5PrescaleWeighted_2026-10-29.root";
  mcName = "rootFiles/scanningOuput/PYTHIA/PYTHIA_DiJet_manualJEC_pThat-15_mu5_pTmu-7to15_hybridSoft_vzReweight_jetTrkMaxFilter_removeHYDJETjet0p35CutOnGen_WDecayFilter_axisSmearScan_genMuTagFix_2026-10-29.root";
  inputTag = "_mu5";
  nFit = (int)(fitMax/ptRelBW + 0.5);
  setJetCollection("PFJets"); initPlotStyle();
  const Model &M1 = models[0];
  TFile *fD = TFile::Open(Form("%s/%s", repo, dataName)), *fM = TFile::Open(Form("%s/%s", repo, mcName));
  if(!fD || !fM || fD->IsZombie() || fM->IsZombie()){ printf("ERROR: inputs\n"); return; }
  const TString tag = Form("fit%g%s", fitMax, inputTag.Data());
  const int NGW = fgrid::NG;
  double edges[NGW + 1]; for(int w = 0; w < NGW; w++) edges[w] = gLo[w]; edges[NGW] = gHi[NGW - 1];
  auto poor = [](const Result &r){ return r.ndf > 0 && r.dev/r.ndf > 2.5; };
  auto atLim = [](const Result &r){ return r.pur < 0.005 || r.pur > 0.995; };
  auto book = [&](const char *n){ TH1D *h = new TH1D(n, "", NGW, edges); h->SetDirectory(nullptr); return h; };

  TH1D *hPD[NWP], *hPM[NWP], *hED[NWP], *hEM[NWP], *hAll = book("h_purPtRelAll"), *hTruth = book("h_purTruth");
  bool open[NWP][NGW] = {};
  for(int p = 0; p < NWP; p++){
    setCats(Form("cut%.2f", wpCut[p]));
    hPD[p] = book(Form("h_purDataEff_%s", wpName[p])); hPM[p] = book(Form("h_purMCEff_%s", wpName[p]));
    hED[p] = book(Form("h_effData_%s", wpName[p])); hEM[p] = book(Form("h_effMC_%s", wpName[p]));
    printf("\n==== CSVv2 > %.2f (%s), fit 0-%.1f GeV, mu5\n", wpCut[p], wpName[p], fitMax);
    printf("  window   | f_tag  dev/ndf | f_untag dev/ndf | eps_b data      MC    | P(eps data)     P(eps MC)  ptRel all  truth\n");
    for(int w = 0; w < NGW; w++){
      Win X; if(!buildPP(fD, fM, gLo[w], gHi[w], X)) return;
      Win T = catWin(X, 1), U = catWin(X, 0), A = allWin(T, U);
      Result rT = fitWin(M1, T, T.d), rU = fitWin(M1, U, U.d);
      const double N = T.nData + U.nData, a = rT.pur*T.nData, b = rU.pur*U.nData;
      const double da2 = pow(rT.epur*T.nData, 2) + rT.pur*rT.pur*T.nData, db2 = pow(rU.epur*U.nData, 2) + rU.pur*rU.pur*U.nData;
      const double eD = a + b > 0. ? a/(a + b) : 0., eeD = a + b > 0. ? sqrt(b*b*da2 + a*a*db2)/pow(a + b, 2) : 0.;
      const double eM = X.t[0].eps[1], fPass = T.nData/N;
      const double pD = (a + b)/N, epD = sqrt(pow(rT.epur*T.nData, 2) + pow(rU.epur*U.nData, 2))/N;
      const double pM = eM > 0. ? rT.pur*fPass/eM : 0., epM = eM > 0. ? rT.epur*fPass/eM : 0.;
      hPD[p]->SetBinContent(w + 1, pD); hPD[p]->SetBinError(w + 1, epD);
      hPM[p]->SetBinContent(w + 1, pM); hPM[p]->SetBinError(w + 1, epM);
      hED[p]->SetBinContent(w + 1, eD); hED[p]->SetBinError(w + 1, eeD); hEM[p]->SetBinContent(w + 1, eM);
      open[p][w] = poor(rT) || poor(rU) || atLim(rT) || atLim(rU);
      if(p == 0){
        Result rA = fitWin(M1, A, A.d);
        hAll->SetBinContent(w + 1, rA.pur); hAll->SetBinError(w + 1, rA.epur); hTruth->SetBinContent(w + 1, A.truthB);
      }
      printf("  %3.0f-%3.0f  | %.3f %5.1f/%d | %.3f  %5.1f/%d | %.3f +- %.3f  %.3f | %.3f +- %.3f  %.3f      %.3f     %.3f%s\n",
             gLo[w], gHi[w], rT.pur, rT.dev, rT.ndf, rU.pur, rU.dev, rU.ndf, eD, eeD, eM, pD, epD, pM, hAll->GetBinContent(w + 1), hTruth->GetBinContent(w + 1),
             open[p][w] ? "  (OPEN)" : "");
    }
  }
  {
    TFile *fo = TFile::Open(Form("%s/rootFiles/bPurityResults/csvV2PurityDataEff_PF_pp_%s.root", repo, tag.Data()), "RECREATE");
    for(int p = 0; p < NWP; p++){ hPD[p]->Write(); hPM[p]->Write(); hED[p]->Write(); hEM[p]->Write(); }
    hAll->Write(); hTruth->Write(); fo->Close();
  }

  // figure: purity (top) and eps_b (bottom), one column per working point
  TCanvas *cv = new TCanvas("cv", "", 2200, 1300);
  const double xL = 0.02, xR = 0.99, yB = 0.02, yM = 0.40, yT = 0.93, wCol = (xR - xL)/NWP;
  TLatex lt; lt.SetNDC(); lt.SetTextFont(43);
  for(int p = 0; p < NWP; p++){
    for(int r = 0; r < 2; r++){
      cv->cd();
      TPad *pd = new TPad(Form("pd%d%d", p, r), "", xL + p*wCol, r == 0 ? yM : yB, xL + (p + 1)*wCol, r == 0 ? yT : yM);
      pd->SetLeftMargin(p == 0 ? 0.22 : 0.); pd->SetRightMargin(0.); pd->SetTopMargin(0.); pd->SetBottomMargin(r == 1 ? 0.24 : 0.);
      pd->Draw(); pd->cd();
      TH1F *fr = pd->DrawFrame(60., r == 0 ? 0. : 0.0001, 300., r == 0 ? 1.15 : 1.3);
      for(TAxis *ax : {fr->GetXaxis(), fr->GetYaxis()}){ ax->SetLabelFont(43); ax->SetLabelSize(40); ax->SetTitleFont(43); ax->SetTitleSize(44); ax->SetNdivisions(505); }
      fr->GetYaxis()->SetTitle(p == 0 ? (r == 0 ? "b purity" : "#varepsilon_{b} (CSVv2)") : ""); fr->GetYaxis()->SetTitleOffset(2.1);
      fr->GetXaxis()->SetTitle(r == 1 ? "jet #it{p}_{T} [GeV]" : ""); fr->GetXaxis()->SetTitleOffset(2.9);
      if(r == 0){
        TH1D *t = (TH1D*) hTruth->Clone(); styleLine(t, hexMC, 4); t->Draw("hist same");
        TH1D *al = (TH1D*) hAll->Clone(); styleH(al, hexBkg2, markOpenDiamond, 2.4); al->Draw("e1 x0 same");
        TH1D *pm = (TH1D*) hPM[p]->Clone(); styleH(pm, hexCorrected, markFilledSquare, 2.0); pm->Draw("e1 x0 same");
        TH1D *pdD = (TH1D*) hPD[p]->Clone(); styleH(pdD, hexData, markFilledCircle, 2.2); pdD->Draw("e1 x0 same");
        lt.SetTextSize(44); lt.DrawLatex(p == 0 ? 0.28 : 0.06, 0.91, Form("CSVv2 > %.2f", wpCut[p]));
        if(p == 0){
          TLegend *lg = makeLegend(0.26, 0.58, 0.99, 0.86, 0.065); lg->SetTextFont(42);
          lg->AddEntry(pdD, "P_{tag} f_{pass} / #varepsilon_{b}(data)", "p");
          lg->AddEntry(pm, "P_{tag} f_{pass} / #varepsilon_{b}(PYTHIA)", "p");
          lg->AddEntry(al, "p_{T}^{rel} fit, all jets", "p");
          lg->AddEntry(t, "PYTHIA truth", "l"); lg->Draw();
        }
      } else {
        TH1D *em = (TH1D*) hEM[p]->Clone(); styleLine(em, hexMC, 4); em->Draw("hist same");
        TH1D *ed = (TH1D*) hED[p]->Clone(); styleH(ed, hexData, markFilledCircle, 2.2); ed->Draw("e1 x0 same");
        if(p == 0){ TLegend *lg = makeLegend(0.26, 0.80, 0.99, 0.98, 0.07); lg->SetTextFont(42); lg->AddEntry(ed, "data, tag / untag fits", "p"); lg->AddEntry(em, "PYTHIA", "l"); lg->Draw(); }
      }
      // open markers: either fit poor or a purity at a limit
      if(r == 0) for(int w = 0; w < NGW; w++) if(open[p][w]){
        TMarker *m = new TMarker(0.5*(gLo[w] + gHi[w]), hPD[p]->GetBinContent(w + 1), markFilledCircle); m->SetMarkerColor(kWhite); m->SetMarkerSize(1.3); m->Draw();
      }
    }
  }
  cv->cd(); lt.SetTextSize(46);
  lt.DrawLatex(xL, 0.955, "#bf{pp, PF jets}, muon-tagged, #mu p_{T} 7-15 GeV (HLT_HIL3Mu5_NHitQ10), p_{T}^{rel} fit 0-5 GeV");
  const TString outDir = Form("%s/figures/bPurity/PFJets_pp/csvV2_2D/", repo); gSystem->mkdir(outDir, true);
  savePdfTight(cv, outDir + "purityDataEff_" + tag + ".pdf");
}
