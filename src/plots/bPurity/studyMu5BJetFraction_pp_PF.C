// Inclusive b-jet fraction (b jets / inclusive jets) in pp PF from the MU5 muon-tagged sample, UNFOLDED,
// against the mu12 result and the PYTHIA gen-level b fraction (2026-10-29, user: "what I want to see next
// is the b-jet inclusive fraction, derived from mu5"). Copy of studyCSVv2BJetFraction_pp_PF.C for one
// working point (CSVv2 loose, P_tag f_pass / eps_b(PYTHIA)), mu5 against mu12.
//
// mu5 chain: BJET_MU5=1 BJET_PURITY_VARIANT=csvV2_loose (headers/functions/purityVariant.h), the four pp
// steps from src/calculateBJetsPerZ/ -> rootFiles/CorrectedBJetSpectra/Data/
// bJetSpectrum_inclusive_PFJets_pp_csvV2loose_mu5.root. Inputs: the prescale-weighted mu5 pp SingleMuon
// scan (HLT_HIL3Mu5_NHitQ10, hybridSoft, muon pT 7-15 GeV), the mu5 PYTHIA templates and response, the
// purity of fitPtRelCSVv2Cut_pp_PF_mu5.C packaged by makeCSVv2PurityFile_pp_PF.C(5.0, "_mu5"); muon data /
// MC scale factor 1; NO Mu5 trigger-efficiency correction (the mu12 data carry the per-muon Mu12 one).
// The mu5 and mu12 pp scans cover the same 761,892,159 events, so their b spectra share one luminosity and
//   f_b(x) = f_b^nominal x h_bJetPt_inclusive(x) / h_bJetPt_inclusive(nominal)   (exact, as the copied macro)
// Errors: statistical (the nominal's, with the b spectrum's own part swapped); the mu5 purity fit treats
// the prescale-weighted counts as Poisson, so its part is ~sqrt(2.8) too small.
//
// Figure: figures/bPurity/PFJets_pp/csvV2_2D/bJetFraction_mu5_unfolded_vsGen.pdf
// Usage, from src/plots/bPurity/:  root -l -b -q studyMu5BJetFraction_pp_PF.C
#include "TH2.h"
#include "TCanvas.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TLine.h"
#include "../../../headers/plotting/plotStyle.h"
#include "../../../headers/plotting/gridPads.h"

void studyMu5BJetFraction_pp_PF(){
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

  const int NW = 4; const double edges[NW+1] = {80., 100., 120., 150., 200.};
  const int NV = 2; const char *vTag[NV] = {"_csvV2loose", "_csvV2loose_mu5"};
  const char *vLab[NV] = {"#mu p_{T} > 15 GeV (Mu12), CSVv2 > 0.54", "#mu p_{T} 7-15 GeV (Mu5), CSVv2 > 0.54"};
  TH1 *bV[NV], *bVs[NV];
  for(int v = 0; v < NV; v++){
    TFile *f = TFile::Open(bBase + vTag[v] + ".root");
    if(!f){ printf("ERROR: missing %s%s.root (run the pp chain first)\n", bBase.Data(), vTag[v]); return; }
    bV[v] = (TH1*) f->Get("h_bJetPt_inclusive"); bVs[v] = (TH1*) f->Get("h_incl_statRel");
  }

  TH1D *hNom = new TH1D("hNom", "", NW, edges), *hNomSys = new TH1D("hNomSys", "", NW, edges), *hGen = new TH1D("hGen", "", NW, edges), *hV[NV];
  for(TH1D *h : {hNom, hNomSys, hGen}) h->SetDirectory(nullptr);
  for(int v = 0; v < NV; v++){ hV[v] = new TH1D(Form("hV%d", v), "", NW, edges); hV[v]->SetDirectory(nullptr); }

  printf("\nInclusive b-jet fraction, pp PF, %% (b jets / inclusive jets), unfolded\n");
  printf("  window    nominal (stat, sys)    PYTHIA gen |  mu12 CSVv2L  /gen |  mu5 CSVv2L  /gen | mu5/mu12\n");
  for(int w = 0; w < NW; w++){
    const double c = 0.5*(edges[w] + edges[w+1]);
    const double f = hF->GetBinContent(hF->FindBin(c)), fs = hFs->GetBinContent(hFs->FindBin(c)), fsy = hFsys->GetBinContent(hFsys->FindBin(c));
    const int x1 = hG->GetXaxis()->FindBin(edges[w] + 1e-6), x2 = hG->GetXaxis()->FindBin(edges[w+1] - 1e-6);
    double bG = 0.; for(int fl : {5, -5, 17}) bG += hG->Integral(x1, x2, hG->GetYaxis()->FindBin(fl), hG->GetYaxis()->FindBin(fl));
    const double fG = bG/hG->Integral(x1, x2, 0, hG->GetNbinsY() + 1);
    hNom->SetBinContent(w + 1, 100.*f); hNom->SetBinError(w + 1, 100.*f*fs);
    hNomSys->SetBinContent(w + 1, 100.*f); hNomSys->SetBinError(w + 1, 100.*f*fsy);
    hGen->SetBinContent(w + 1, 100.*fG); hGen->SetBinError(w + 1, 0.);
    const int ib = bN->FindBin(c); const double sN = bNs->GetBinContent(bNs->FindBin(c));
    printf("  %3.0f-%3.0f   %.2f +- %.2f +- %.2f     %.2f     |", edges[w], edges[w+1], 100.*f, 100.*f*fs, 100.*f*fsy, 100.*fG);
    for(int v = 0; v < NV; v++){
      const double r = bV[v]->GetBinContent(ib)/bN->GetBinContent(ib), sV = bVs[v]->GetBinContent(bVs[v]->FindBin(c));
      const double fv = f*r, efv = fv*sqrt(TMath::Max(0., fs*fs - sN*sN + sV*sV));
      hV[v]->SetBinContent(w + 1, 100.*fv); hV[v]->SetBinError(w + 1, 100.*efv);
      printf("  %.2f +- %.2f  %.2f |", 100.*fv, 100.*efv, fv/fG);
    }
    printf("  %.3f\n", hV[1]->GetBinContent(w + 1)/hV[0]->GetBinContent(w + 1));
  }

  // top: fractions; bottom: / PYTHIA gen
  TCanvas *cv = new TCanvas("cv", "", 1000, 1050);
  GridPads g = makeGridPads(cv, 1, 2, 0.14, 0.04, 0.10, 0.06);
  const double split = 0.10 + 0.32*(1. - 0.10 - 0.06);
  g.at(0, 0)->SetPad(0., split, 1., 1.); g.at(0, 0)->SetTopMargin(0.06/(1. - split)); g.at(0, 0)->SetBottomMargin(0.);
  g.at(0, 1)->SetPad(0., 0., 1., split); g.at(0, 1)->SetBottomMargin(0.10/split); g.at(0, 1)->SetTopMargin(0.);
  const char *hexV[NV] = {okabeHex[5], okabeHex[6]};
  const int markV[NV] = {markFilledSquare, markFilledDiamond};
  g.at(0, 0)->cd();
  TH1F *fr = gPad->DrawFrame(80., 0., 200., 9.0); fr->GetXaxis()->SetLabelSize(0.); fr->GetYaxis()->SetLabelSize(0.05); fr->GetYaxis()->SetNdivisions(505);
  hNomSys->SetFillColorAlpha(kGray + 1, 0.45); hNomSys->SetLineWidth(0); hNomSys->SetMarkerSize(0); hNomSys->Draw("E2 SAME");
  styleLine(hGen, "#8C8C8C", 4); hGen->SetLineStyle(7); hGen->Draw("HIST SAME");
  styleH(hNom, hexData, markFilledCircle, 2.6); hNom->SetLineWidth(3); hNom->Draw("E1 X0 SAME");
  TLegend *lg = makeLegend(0.18, 0.64, 0.95, 0.88, 0.040);
  lg->AddEntry(hNom, "nominal (Mu12, #it{p}_{T}^{rel} fit of all jets)", "pe");
  for(int v = 0; v < NV; v++){
    styleH(hV[v], hexV[v], markV[v], v == 1 ? 3.0 : 2.4); hV[v]->SetLineWidth(3); hV[v]->Draw("E1 X0 SAME");
    lg->AddEntry(hV[v], vLab[v], "pe");
  }
  lg->AddEntry(hGen, "PYTHIA (gen)", "l");
  lg->Draw();
  gPad->RedrawAxis();
  g.at(0, 1)->cd();
  TH1F *fr2 = gPad->DrawFrame(80., 0.5, 200., 2.2); fr2->GetXaxis()->SetLabelSize(0.10); fr2->GetYaxis()->SetLabelSize(0.10);
  fr2->GetYaxis()->SetNdivisions(504); fr2->GetXaxis()->SetTickLength(0.07);
  TLine *u = new TLine(80., 1., 200., 1.); u->SetLineStyle(2); u->SetLineWidth(2); u->Draw();
  TH1D *rs = (TH1D*) hNomSys->Clone("rSys"); rs->Divide(hGen); rs->Draw("E2 SAME");
  TH1D *rn = (TH1D*) hNom->Clone("rNom"); rn->Divide(hGen); rn->Draw("E1 X0 SAME");
  for(int v = 0; v < NV; v++){ TH1D *r = (TH1D*) hV[v]->Clone(Form("r%d", v)); r->Divide(hGen); r->Draw("E1 X0 SAME"); }
  gPad->RedrawAxis();
  cv->cd(); TLatex a; a.SetNDC(); a.SetTextFont(42); a.SetTextSize(0.040);
  a.SetTextAlign(31); a.DrawLatex(0.96, 0.012, "#it{p}_{T}^{jet} (GeV)");
  a.SetTextAngle(90); a.DrawLatex(0.045, 0.94, "b jets / inclusive jets (%)"); a.DrawLatex(0.045, split - 0.01, "/ PYTHIA gen");
  g.cmsLabel(cv, "Internal", "pp (5.02 TeV)");
  const TString out = repo + "/figures/bPurity/PFJets_pp/csvV2_2D/bJetFraction_mu5_unfolded_vsGen.pdf";
  savePdfTight(cv, out);
  printf("\nfigure %s\n", out.Data());
}
