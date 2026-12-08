// STUDY (2026-12-07, user): the NOMINAL surface purity fit run directly in the unfolding buffer bins 60-70 and 70-80 GeV,
// against the values the chain uses there (the pTrel-only purity rescaled through the four-category fit,
// bPuritySys_*_csvV2_2D7bins.root). Same fit as the nominal (ssurf::psimple: 25 x 25 cells, f_b free, c / light at MC,
// Poisson + Barlow-Beeston lite, g->bb natural x 1.175), windows built by buildPP / buildPb of
// fitPtRelCSVv2Cut_lowPt_PF.C. Check: the same builders at 80-90 and 90-100 GeV must return the nominal purity.
// Diagnostics: chi2 / cells, data in cells without simulated jets, and in PbPb the DiJet sample fitted as pseudo-data
// (templates at the natural g->bb share), pull at DiJet's effective statistics. Nothing is written to the chain.
// Outputs: figures/bPurity/PFJets_PbPb/csvV2/lowPt/surfaceFitLowPt.pdf,
//          rootFiles/bPurityResults/surfaceFitLowPt_PF.root (h_purDirect_<sys>)
// Usage (from src/plots/bPurity/, BJET_SS_ENGINE unset):  root -l -b -q -e '#define BJET_PT_7BINS 1' studySurfaceFitLowPt_PF.C
#include "../../systematics/systematics_simpleSurface_PF.C"
#include "fitPtRelCSVv2Cut_lowPt_PF.C"

void studySurfaceFitLowPt_PF(){
  using namespace ssurf;
  setvbuf(stdout, nullptr, _IOLBF, 0);
  setUniform(); nFit = nPR; gsMult = 1.175;
  setJetCollection("PFJets"); initPlotStyle(); gStyle->SetOptStat(0);
  fDpp = TFile::Open(Form("%s/%s", repo, dataName)); fMpp = TFile::Open(Form("%s/%s", repo, mcName)); fDAA = TFile::Open(Form("%s/%s", repo, dataPbPb));
  for(int s = 0; s < NS; s++) fS[s] = TFile::Open(Form("%s/%s", repo, Form(phFmt, sName[s])));
  if(!fDpp || !fMpp || !fDAA || !fS[0] || !fS[1] || !fS[2] || tvfEng){ printf("ERROR: inputs (or BJET_SS_ENGINE set)\n"); return; }
  const int NL = 6;
  const double e[NL + 1] = {60., 70., 80., 90., 100., 110., 120.};
  const char *sTag[5] = {"pp", "C4", "C3", "C2", "C1"}, *sName5[5] = {"pp", "PbPb 50-80%", "PbPb 30-50%", "PbPb 10-30%", "PbPb 0-10%"};
  const int sysIdx[5] = {0, 4, 3, 2, 1};
  TH1D *hDir[5], *hUsed[5];
  TFile *fo = TFile::Open(Form("%s/rootFiles/bPurityResults/surfaceFitLowPt_PF.root", repo), "RECREATE");
  for(int s = 0; s < 5; s++){
    const int sy = sysIdx[s];
    TFile *fn = TFile::Open(Form("%s/rootFiles/systematics/%s_csvV2_2D7bins.root", repo, sy == 0 ? "bPuritySys_total_PFJets_pp" : "bPuritySys_PFJets_PbPb"));
    TH1 *nom = (TH1*) fn->Get(sy == 0 ? TString("h_bPurity_nominal") : TString("h_bPurity_nominal_") + sTag[s]);
    if(!nom){ printf("ERROR: nominal purity %s\n", sTag[s]); return; }
    hDir[s] = new TH1D(Form("h_purDirect_%s", sTag[s]), "", NL, e); hDir[s]->SetDirectory(nullptr);
    hUsed[s] = new TH1D(Form("h_purUsed_%s", sTag[s]), "", NL, e); hUsed[s]->SetDirectory(nullptr);
    printf("\n==== %s\n  window  | jets    | direct fit      | used in chain   | used / direct | chi2/cells | no-MC data | DiJet pseudo-data: fit - truth (pull)\n", sName5[s]);
    for(int w = 0; w < NL; w++){
      const double lo = e[w], hi = e[w + 1];
      static Win X; double nb = 0., nl = 0.;
      if(sy == 0){ if(!plow::buildPP(fDpp, fMpp, lo, hi, X)) return; }
      else if(!plow::buildPb(fDAA, sy - 1, lo, hi, X, nb, nl)) return;
      const Fit f = psimple(X, true);
      const int b = nom->FindBin(0.5*(lo + hi));
      const double u = nom->GetBinContent(b), eu = nom->GetBinError(b);
      hDir[s]->SetBinContent(w + 1, f.p); hDir[s]->SetBinError(w + 1, f.e);
      hUsed[s]->SetBinContent(w + 1, u); hUsed[s]->SetBinError(w + 1, eu);
      TString clos = "-";
      if(sy > 0){
        gsMult = 1.0;
        static Win T; if(!plow::buildPb(fDAA, sy - 1, lo, hi, T, nb, nl)) return;
        gsMult = 1.175;
        static double ps[KMAX][NPR], pe[KMAX][NPR];
        for(int k = 0; k < KMAX; k++) for(int j = 0; j < NPR; j++){ ps[k][j] = 0.; pe[k][j] = 0.; }
        if(!fillCounts(fS[0], names(h3, {"allJets"}, sy - 1), lo, hi, ps, pe)) return;
        double sum = 0., var = 0.; for(int k = 0; k < K; k++) for(int j = 0; j < nPR; j++){ sum += ps[k][j]; var += pe[k][j]; }
        Arr bb; if(!fillArr(fS[0], names(h3, {"bJets", "bGSJets"}, sy - 1), lo, hi, bb)) return;
        if(sum > 0.){
          const double truth = bb.tot()/sum, nEff = sum*sum/var, sc = T.nData/sum;
          for(int k = 0; k < K; k++) for(int j = 0; j < nPR; j++) T.d[k][j] = ps[k][j]*sc;
          const Fit c = psimple(T);
          const double err = c.efb*sqrt(TMath::Max(1., T.nData/nEff));
          clos = TString::Format("%+.3f (%+.1f), DiJet Neff %.0f", c.fb - truth, err > 0. ? (c.fb - truth)/err : 0., nEff);
        }
      }
      printf("  %3.0f-%3.0f | %7.0f | %.3f +- %.3f  | %.3f +- %.3f  |     %.3f     |   %5.2f    |   %5.2f%%   | %s%s\n", lo, hi, X.nData, f.p, f.e, u, eu,
             f.p > 0. ? u/f.p : 0., f.nChi > 0 ? f.chi2/f.nChi : 0., 100.*f.noMC, clos.Data(), f.status == 0 ? "" : Form("  [fit status %d]", f.status));
    }
    fo->cd(); hDir[s]->Write(); hUsed[s]->Write(); fn->Close();
  }
  fo->Close();

  TCanvas *cv = new TCanvas("cvLow", "", 2200, 700);
  GridPads g = makeGridPads(cv, 5, 1, 0.065, 0.01, 0.14, 0.10);
  for(int s = 0; s < 5; s++){
    g.at(s, 0)->cd();
    TH1F *fr = gPad->DrawFrame(60., 0.2, 120., 0.75); g.styleFrame(fr, s, 0, 0.055);
    if(s > 0) fr->GetXaxis()->ChangeLabel(1, -1, 0.);   // the "60" on the seam is clipped
    TBox *bx = new TBox(60., 0.2, 80., 0.75); bx->SetFillColorAlpha(kGray, 0.35); bx->Draw();
    styleH(hUsed[s], okabeHex[1], markFilledSquare, 1.8); hUsed[s]->SetLineWidth(3); hUsed[s]->Draw("E1 X0 SAME");
    styleH(hDir[s], hexData, markFilledCircle, 1.8); hDir[s]->SetLineWidth(3);
    hDir[s]->Draw("E1 X0 SAME");
    gPad->RedrawAxis();
    g.text(s, 0, 0.09, sName5[s]);
    if(s == 0){
      TLegend *lg = makeLegend(0.30, 0.17, 0.99, 0.33, 0.052);
      lg->AddEntry(hDir[s], "surface fit", "pe"); lg->AddEntry(hUsed[s], "used in chain", "pe"); lg->Draw();
    }
  }
  g.titles(cv, "#it{p}_{T}^{jet} (GeV)", "b purity", 0.060, 0.022, 0.025);
  g.cmsLabel(cv, "Internal", "5.02 TeV", 1.3);
  const TString out = Form("%s/figures/bPurity/PFJets_PbPb/csvV2/lowPt/surfaceFitLowPt.pdf", repo);
  savePdfTight(cv, out);
  printf("figure %s\n", out.Data());
}
