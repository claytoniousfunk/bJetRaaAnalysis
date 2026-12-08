// Inclusive b-jet fraction (b jets / inclusive jets) in pp PF with the b purity from the CSVv2-split muon ln|IP3D|
// fits, UNFOLDED, against the PYTHIA gen-level b fraction (2026-10-27, user: "what is the inclusive b-jet fraction
// measurement when we use ip3d"). Copy of studyCSVv2BJetFraction_pp_PF.C.
//
// Purity: the purity of ALL muon-tagged jets, (f_b^tag N^tag + f_b^untag N^untag) / N, from separate ln|IP3D| fits to
// the CSVv2-tagged and untagged jets at each working point (plotCSVv2TagEffFromIP3DFits_pp_PF.C, raw PYTHIA b / c /
// light templates, h_purAll_<wp>_pp), packaged by makeIP3DPurityFile_pp_PF.C. No b-tag efficiency enters: the
// working point only decides how the jets are split before the IP fit. The pp b-jet chain (construct -> unfold ->
// muon reco eff -> tag frequency) is rerun per working point with BJET_PURITY_VARIANT=ip3d_<vt><wp>.
// Fraction, errors, PYTHIA gen: as studyCSVv2BJetFraction_pp_PF.C (exact rescaling of the nominal fraction by the
// unfolded b spectra; statistical only for the IP3D points).
//
// fitTag = the efficiency file's suffix: "_3tpl_lcPrior20" (light / c within 20% of PYTHIA, default), "_3tpl_lcPrior5",
// "_3tpl" (free).
// Figure: figures/bPurity/PFJets_pp/IP3D/bJetFraction_IP3D<fitTag>_unfolded_vsGen.pdf
// Usage, from src/plots/bPurity/:  root -l -b -q 'studyIP3DBJetFraction_pp_PF.C("_3tpl_lcPrior20")'
//   (after the efficiency macro, makeIP3DPurityFile_pp_PF.C(fitTag) and the four pp chain steps per working point)
#include "TH2.h"
#include "TCanvas.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TLine.h"
#include "../../../headers/plotting/plotStyle.h"
#include "../../../headers/plotting/gridPads.h"
#include "makeIP3DPurityFile_pp_PF.C"

void studyIP3DBJetFraction_pp_PF(TString fitTag = "_3tpl_lcPrior20"){
  const TString vt = ip3dVarTag(fitTag);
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
    TFile *f = TFile::Open(bBase + Form("_ip3d%s%s.root", vt.Data(), wp[p]));
    if(!f){ printf("ERROR: run the pp chain with BJET_PURITY_VARIANT=ip3d_%s%s first\n", vt.Data(), wp[p]); return; }
    bC[p] = (TH1*) f->Get("h_bJetPt_inclusive"); bCs[p] = (TH1*) f->Get("h_incl_statRel");
  }

  TH1D *hNom = new TH1D("hNom", "", NW, edges), *hNomSys = new TH1D("hNomSys", "", NW, edges), *hGen = new TH1D("hGen", "", NW, edges), *hCSV[NWP];
  for(TH1D *h : {hNom, hNomSys, hGen}) h->SetDirectory(nullptr);
  for(int p = 0; p < NWP; p++){ hCSV[p] = new TH1D(Form("hCSV_%s", wp[p]), "", NW, edges); hCSV[p]->SetDirectory(nullptr); }

  printf("\nInclusive b-jet fraction, pp PF, %% (b jets / inclusive jets), unfolded; purity from CSVv2-split ln|IP3D| fits (%s)\n", fitTag.Data());
  printf("  window    nominal (stat, sys)    PYTHIA gen |");
  for(int p = 0; p < NWP; p++) printf("   IP3D,CSVv2 %.2f /gen", cut[p]);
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
    lg->AddEntry(hCSV[p], Form("IP3D, split at CSVv2 %.2f", cut[p]), "pe");
  }
  lg->AddEntry(hGen, "PYTHIA (gen)", "l");
  lg->Draw();
  gPad->RedrawAxis();
  g.at(0, 1)->cd();
  TH1F *fr2 = gPad->DrawFrame(80., 0.4, 200., 2.1); fr2->GetXaxis()->SetLabelSize(0.10); fr2->GetYaxis()->SetLabelSize(0.10);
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
  const TString out = repo + "/figures/bPurity/PFJets_pp/IP3D/bJetFraction_IP3D" + fitTag + "_unfolded_vsGen.pdf";
  savePdfTight(cv, out);
  printf("\nfigure %s\n", out.Data());
}
