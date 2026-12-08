// Inclusive b-jet fraction (b jets / inclusive jets) in pp PF with the b purity from the CSVv2 cut
// fits, UNFOLDED, against the PYTHIA gen-level b fraction (2026-10-24, user: "calculate the inclusive
// bjet fraction from this new csvv2 fitting method", then "unfold and compare to gen").
//
// The pp b-jet chain (constructBJetSpectrum -> unfoldBJetSpectrum -> correctMuonRecoEff ->
// correctMuonTagFrequency, *_caloJets_pp.C with "PFJets") is rerun per working point with
// BJET_PURITY_VARIANT=csvV2_<wp> (headers/functions/purityVariant.h), reading the purity files of
// makeCSVv2PurityFile_pp_PF.C: P_CSVv2 = P_tag f_pass / eps_b(PYTHIA), the purity of ALL muon-tagged
// jets implied by the cut, with the data / PYTHIA b-tag efficiency taken as 1. Output
// rootFiles/CorrectedBJetSpectra/Data/bJetSpectrum_inclusive_PFJets_pp_csvV2<wp>.root.
// (csvV2_nomcheck = the nominal purity file under the variant suffix: reproduces the nominal
// bJetSpectrum_inclusive_PFJets_pp.root bin for bin, 2026-10-24.)
//
// Fraction: the inclusive spectrum is the same for every working point, so
//   f_b^CSVv2 = f_b^nominal x h_bJetPt_inclusive(CSVv2) / h_bJetPt_inclusive(nominal)   (exact)
//   f_b^nominal  h_nom_bOverIncl_pp of the nominal deck-chain file, whose pp b spectrum is
//                bJetSpectrum_inclusive_PFJets_pp.root
// Errors: statistical, the nominal fraction's with the b spectrum's own statistical part swapped
// for the CSVv2 one (h_incl_statRel); the nominal systematic band is drawn for the nominal only.
// PYTHIA: GEN-level b (flavor creation + g->bb, gen-jet flavor) / all gen jets, h_inclGenJetPt_flavor
// of the 2026-10-24 PYTHIA scan.
//
// Figure: figures/bPurity/PFJets_pp/csvV2_2D/bJetFraction_CSVv2_unfolded_vsGen.pdf
// Usage, from src/plots/bPurity/:  root -l -b -q studyCSVv2BJetFraction_pp_PF.C
#include "TH2.h"
#include "TCanvas.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TLine.h"
#include "../../../headers/plotting/plotStyle.h"
#include "../../../headers/plotting/gridPads.h"

void studyCSVv2BJetFraction_pp_PF(){
  initPlotStyle();
  const TString repo = "/home/clayton/Analysis/code/bJetRaaAnalysis";
  const TString fracName = repo + "/rootFiles/systematics/bJetsPerZSys_PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly_noRecoFloor_normSep_noStitch.root";
  const TString bBase    = repo + "/rootFiles/CorrectedBJetSpectra/Data/bJetSpectrum_inclusive_PFJets_pp";
  const TString mcName   = repo + "/rootFiles/scanningOuput/PYTHIA/PYTHIA_DiJet_manualJEC_pThat-15_mu12_pTmu-15to999_tight_vzReweight_jetTrkMaxFilter_removeHYDJETjet0p35CutOnGen_WDecayFilter_axisSmearScan_genMuTagFix_2026-10-24.root";
  TFile *fF = TFile::Open(fracName), *fBN = TFile::Open(bBase + ".root"), *fM = TFile::Open(mcName);
  if(!fF || !fBN || !fM){ printf("ERROR: inputs\n"); return; }
  TH1 *hF = (TH1*) fF->Get("h_nom_bOverIncl_pp"), *hFs = (TH1*) fF->Get("h_statRel_bOverIncl_pp"), *hFsys = (TH1*) fF->Get("h_sysRel_total_bOverIncl_pp");
  TH1 *bN = (TH1*) fBN->Get("h_bJetPt_inclusive"), *bNs = (TH1*) fBN->Get("h_incl_statRel");
  TH2 *hG = (TH2*) fM->Get("h_inclGenJetPt_flavor");
  if(!hF || !hFs || !hFsys || !bN || !bNs || !hG){ printf("ERROR: histograms missing\n"); return; }

  // results are quoted at 80-200 GeV, the chain's reporting range
  const int NW = 4; const double edges[NW+1] = {80., 100., 120., 150., 200.};
  const int NWP = 4; const char *wp[NWP] = {"loose", "medium", "shapes", "tight"}; const double cut[NWP] = {0.54, 0.84, 0.90, 0.96};
  TH1 *bC[NWP], *bCs[NWP];
  for(int p = 0; p < NWP; p++){
    TFile *f = TFile::Open(bBase + Form("_csvV2%s.root", wp[p]));
    if(!f){ printf("ERROR: run the pp chain with BJET_PURITY_VARIANT=csvV2_%s first\n", wp[p]); return; }
    bC[p] = (TH1*) f->Get("h_bJetPt_inclusive"); bCs[p] = (TH1*) f->Get("h_incl_statRel");
  }

  TH1D *hNom = new TH1D("hNom", "", NW, edges), *hNomSys = new TH1D("hNomSys", "", NW, edges), *hGen = new TH1D("hGen", "", NW, edges), *hCSV[NWP];
  for(TH1D *h : {hNom, hNomSys, hGen}) h->SetDirectory(nullptr);
  for(int p = 0; p < NWP; p++){ hCSV[p] = new TH1D(Form("hCSV_%s", wp[p]), "", NW, edges); hCSV[p]->SetDirectory(nullptr); }

  printf("\nInclusive b-jet fraction, pp PF, %% (b jets / inclusive jets), unfolded; CSVv2 purity with eps_b(PYTHIA)\n");
  printf("  window    nominal (stat, sys)    PYTHIA gen |");
  for(int p = 0; p < NWP; p++) printf("   CSVv2>%.2f  /gen", cut[p]);
  printf("\n");
  for(int w = 0; w < NW; w++){
    const double c = 0.5*(edges[w] + edges[w+1]);
    const double f = hF->GetBinContent(hF->FindBin(c)), fs = hFs->GetBinContent(hFs->FindBin(c)), fsy = hFsys->GetBinContent(hFsys->FindBin(c));
    const int x1 = hG->GetXaxis()->FindBin(edges[w] + 1e-6), x2 = hG->GetXaxis()->FindBin(edges[w+1] - 1e-6);
    double bG = 0.; for(int fl : {5, -5, 17}) bG += hG->Integral(x1, x2, hG->GetYaxis()->FindBin(fl), hG->GetYaxis()->FindBin(fl));
    const double fG = bG/hG->Integral(x1, x2, 0, hG->GetNbinsY() + 1);
    hNom->SetBinContent(w + 1, 100.*f); hNom->SetBinError(w + 1, 100.*f*fs);
    hNomSys->SetBinContent(w + 1, 100.*f); hNomSys->SetBinError(w + 1, 100.*f*fsy);
    hGen->SetBinContent(w + 1, 100.*fG); hGen->SetBinError(w + 1, 0.);   // PYTHIA statistics negligible; no sqrt(N) default
    const int ib = bN->FindBin(c); const double sN = bNs->GetBinContent(bNs->FindBin(c));
    printf("  %3.0f-%3.0f   %.2f +- %.2f +- %.2f     %.2f     |", edges[w], edges[w+1], 100.*f, 100.*f*fs, 100.*f*fsy, 100.*fG);
    for(int p = 0; p < NWP; p++){
      const double r = bC[p]->GetBinContent(ib)/bN->GetBinContent(ib), sC = bCs[p]->GetBinContent(bCs[p]->FindBin(c));
      const double fc = f*r, efc = fc*sqrt(TMath::Max(0., fs*fs - sN*sN + sC*sC));
      hCSV[p]->SetBinContent(w + 1, 100.*fc); hCSV[p]->SetBinError(w + 1, 100.*efc);
      printf("   %.2f +- %.2f  %.2f", 100.*fc, 100.*efc, fc/fG);
    }
    printf("   | nominal/gen %.2f\n", f/fG);
  }

  // top: fractions; bottom: / PYTHIA gen
  TCanvas *cv = new TCanvas("cv", "", 1000, 1050);
  GridPads g = makeGridPads(cv, 1, 2, 0.14, 0.04, 0.10, 0.06);
  const double split = 0.10 + 0.32*(1. - 0.10 - 0.06);
  g.at(0, 0)->SetPad(0., split, 1., 1.); g.at(0, 0)->SetTopMargin(0.06/(1. - split)); g.at(0, 0)->SetBottomMargin(0.);
  g.at(0, 1)->SetPad(0., 0., 1., split); g.at(0, 1)->SetBottomMargin(0.10/split); g.at(0, 1)->SetTopMargin(0.);
  const char *hexWP[NWP] = {okabeHex[5], okabeHex[1], okabeHex[2], okabeHex[6]};
  const int markWP[NWP] = {markFilledSquare, markFilledDiamond, markFilledCircle, 34};
  g.at(0, 0)->cd();
  TH1F *fr = gPad->DrawFrame(80., 0., 200., 8.0); fr->GetXaxis()->SetLabelSize(0.); fr->GetYaxis()->SetLabelSize(0.05); fr->GetYaxis()->SetNdivisions(505);
  hNomSys->SetFillColorAlpha(kGray + 1, 0.45); hNomSys->SetLineWidth(0); hNomSys->SetMarkerSize(0); hNomSys->Draw("E2 SAME");
  styleLine(hGen, "#8C8C8C", 4); hGen->SetLineStyle(7); hGen->Draw("HIST SAME");
  styleH(hNom, hexData, markFilledCircle, 2.6); hNom->SetLineWidth(3); hNom->Draw("E1 X0 SAME");
  TLegend *lg = makeLegend(0.18, 0.62, 0.95, 0.86, 0.042); lg->SetNColumns(2);
  lg->AddEntry(hNom, "nominal (#it{p}_{T}^{rel} fit)", "pe");
  for(int p = 0; p < NWP; p++){
    styleH(hCSV[p], hexWP[p], markWP[p], 2.4); hCSV[p]->SetLineWidth(3); hCSV[p]->Draw("E1 X0 SAME");
    lg->AddEntry(hCSV[p], Form("CSVv2 > %.2f", cut[p]), "pe");
  }
  lg->AddEntry(hGen, "PYTHIA (gen)", "l");
  lg->Draw();
  gPad->RedrawAxis();
  g.at(0, 1)->cd();
  TH1F *fr2 = gPad->DrawFrame(80., 0.5, 200., 1.7); fr2->GetXaxis()->SetLabelSize(0.10); fr2->GetYaxis()->SetLabelSize(0.10);
  fr2->GetYaxis()->SetNdivisions(504); fr2->GetXaxis()->SetTickLength(0.07);
  TLine *u = new TLine(80., 1., 200., 1.); u->SetLineStyle(2); u->SetLineWidth(2); u->Draw();
  TH1D *rs = (TH1D*) hNomSys->Clone("rSys"); rs->Divide(hGen); rs->Draw("E2 SAME");
  TH1D *rn = (TH1D*) hNom->Clone("rNom"); rn->Divide(hGen); rn->Draw("E1 X0 SAME");
  for(int p = 0; p < NWP; p++){ TH1D *r = (TH1D*) hCSV[p]->Clone(Form("r%d", p)); r->Divide(hGen); r->Draw("E1 X0 SAME"); }
  gPad->RedrawAxis();
  cv->cd(); TLatex a; a.SetNDC(); a.SetTextFont(42); a.SetTextSize(0.040);
  a.SetTextAlign(31); a.DrawLatex(0.96, 0.012, "#it{p}_{T}^{jet} (GeV)");
  a.SetTextAngle(90); a.DrawLatex(0.045, 0.94, "b jets / inclusive jets (%)"); a.DrawLatex(0.045, split - 0.01, "/ PYTHIA gen");
  g.cmsLabel(cv, "Internal", "pp (5.02 TeV)");
  const TString out = repo + "/figures/bPurity/PFJets_pp/csvV2_2D/bJetFraction_CSVv2_unfolded_vsGen.pdf";
  savePdfTight(cv, out);
  printf("\nfigure %s\n", out.Data());
}
