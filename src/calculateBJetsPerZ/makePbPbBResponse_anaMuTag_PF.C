// makePbPbBResponse_anaMuTag_PF.C  (2026-12-07)
//
// PbPb muon-tagged b-jet responses with the ANALYSIS muon tag, from the 2026-11-12 PYTHIA+HYDJET response scans
// (DiJet, MuJet, BJet; plain PF, ultraFine), against the February 2026 response the chain uses (jet-tree muon tag).
// (1) Compares, per nominal class and gen-pT window, <reco/gen>, its RMS and the fraction reconstructed below the
//     60 GeV floor of the four responses (each outlier-clipped as the chain does).
// (2) Writes two response files with the February file's layout (nominal classes C1..C4), read by the chain with
//     BJET_PBPB_RESP=anaDiJet | anaComb (jetCollectionInputs.h):
//       anaDiJet  the DiJet scan, slices summed
//       anaComb   the three samples combined per gen column: unit-normalized reco shapes averaged with weights equal
//                 to each sample's effective entries in the column, times the DiJet gen spectrum (never hadded: each
//                 sample carries its own forest weight)
//     h_inclGenJetPt_flavor_C<c> and h_inclGenJetPt_inclGenMuonTag_flavor_C<c> (the chain's tag-frequency
//     cross-check only) are the DiJet ones in both.
// Output: rootFiles/BJetPerZ_PFJets/responses/PbPb_bResponse_anaMuTag_{DiJet,combined}.root,
//         figures/unfolding/bResponse_PbPb_anaMuTag_samples.pdf
// Run from src/calculateBJetsPerZ/:  root -l -b -q makePbPbBResponse_anaMuTag_PF.C
#include "../../headers/plotting/plotStyle.h"
#include "../../headers/plotting/gridPads.h"
#include "../../headers/functions/clipResponseOutliers.h"
#include <vector>

namespace mkr {
const TString repo = "/home/clayton/Analysis/code/bJetRaaAnalysis";
const TString scan = repo + "/rootFiles/scanningOuput/PYTHIAHYDJET/PYTHIAHYDJET_response_%s_manualJEC_anaMuTag_pThat-15_mu12_pTmu-15_tight_vzReweight_hiBinReweight_hiBinShift-10_jetTrkMaxFilter_doPThatCorrelationFilterTight_2026-11-12_ultraFineCentBins.root";
const TString feb = "/home/clayton/Analysis/code/bJetMuonTaggingAnalysis/rootFiles/scanningOutput/PYTHIAHYDJET/latest/response/PYTHIAHYDJET_response_DiJet_pThat-15_mu12_pTmu-15_tight_vzReweight_hiBinReweight_hiBinShift-10_leadingXjetDumpFilter_jetTrkMaxFilter_removeHYDJETjet0p35CutOnGen_weightCut_2026-2-18_muTaggedJetsNoTrigger.root";
const int sLo[4] = {1, 3, 7, 11}, sHi[4] = {2, 6, 10, 16};   // 0-10, 10-30, 30-50, 50-80%
const char *cl[4] = {"0-10%", "10-30%", "30-50%", "50-80%"};
const int NW = 5; const double we[NW + 1] = {80, 100, 120, 150, 200, 300};

TH2D* slices(TFile *f, const char *fmt, int c, const char *name){
  TH2D *s = nullptr;
  for(int i = sLo[c]; i <= sHi[c]; i++){ TH2D *h = (TH2D*) f->Get(Form(fmt, i));
    if(!h){ printf("ERROR: %s missing in %s\n", Form(fmt, i), gSystem->BaseName(f->GetName())); gSystem->Exit(1); }
    if(!s){ s = (TH2D*) h->Clone(name); s->SetDirectory(nullptr); } else s->Add(h); }
  return s;
}
// reco/gen moments in a gen window (x reco, y gen): mean, its error, RMS, error of RMS, fraction below the floor
struct Mom { double m = 0, em = 0, r = 0, er = 0, below = 0; };
Mom moments(const TH2D *h, double lo, double hi){
  double sw = 0, v = 0, s1 = 0, s2 = 0, sb = 0;
  for(int iy = 1; iy <= h->GetNbinsY(); iy++){ const double g = h->GetYaxis()->GetBinCenter(iy); if(g < lo || g > hi) continue;
    for(int ix = 1; ix <= h->GetNbinsX(); ix++){ const double w = h->GetBinContent(ix, iy); if(w <= 0) continue;
      const double r = h->GetXaxis()->GetBinCenter(ix)/g, e = h->GetBinError(ix, iy);
      sw += w; v += e*e; s1 += w*r; s2 += w*r*r; if(h->GetXaxis()->GetBinCenter(ix) < 60.) sb += w; } }
  Mom o; if(sw <= 0) return o;
  const double n = v > 0 ? sw*sw/v : 0;
  o.m = s1/sw; o.r = sqrt(TMath::Max(0., s2/sw - o.m*o.m)); o.below = sb/sw;
  if(n > 1){ o.em = o.r/sqrt(n); o.er = o.r/sqrt(2*n); }
  return o;
}
}

void makePbPbBResponse_anaMuTag_PF(){
  using namespace mkr; initPlotStyle();
  const char *sn[3] = {"DiJet", "MuJet", "BJet"};
  TFile *fF = TFile::Open(feb), *fS[3];
  for(int i = 0; i < 3; i++) fS[i] = TFile::Open(Form(scan.Data(), sn[i]));
  if(!fF || !fS[0] || !fS[1] || !fS[2]){ printf("ERROR: inputs\n"); return; }
  gSystem->mkdir(repo + "/rootFiles/BJetPerZ_PFJets/responses", true);
  TFile *oD = TFile::Open(repo + "/rootFiles/BJetPerZ_PFJets/responses/PbPb_bResponse_anaMuTag_DiJet.root", "RECREATE");
  TFile *oC = TFile::Open(repo + "/rootFiles/BJetPerZ_PFJets/responses/PbPb_bResponse_anaMuTag_combined.root", "RECREATE");
  TH1D *hM[4][4], *hR[4][4];   // [sample: Feb, DiJet, MuJet, BJet][class]
  for(int c = 0; c < 4; c++){
    TH2D *R[4];
    TH2D *F = (TH2D*) fF->Get(Form("h_matchedRecoJetPt_genJetPt_bJets_C%d", c + 1));
    if(!F){ printf("ERROR: February response\n"); return; }
    R[0] = (TH2D*) F->Clone(Form("Rfeb_%d", c)); R[0]->SetDirectory(nullptr);
    TH2D *raw[3];
    for(int i = 0; i < 3; i++){
      raw[i] = slices(fS[i], "h_matchedRecoJetPt_genJetPt_bJets_C%d_muTagged", c, Form("R%s_%d", sn[i], c));
      R[i + 1] = (TH2D*) raw[i]->Clone(Form("Rc%s_%d", sn[i], c)); R[i + 1]->SetDirectory(nullptr);
    }
    for(int i = 0; i < 4; i++) clipResponseOutliers(R[i], 100., false);
    // combined, per gen column
    TH2D *C = (TH2D*) raw[0]->Clone(Form("Rcomb_%d", c)); C->SetDirectory(nullptr); C->Reset();
    const int nx = C->GetNbinsX(), ny = C->GetNbinsY();
    for(int i = 1; i < 3; i++) if(raw[i]->GetNbinsX() != nx || raw[i]->GetNbinsY() != ny){ printf("ERROR: binnings differ\n"); return; }
    for(int iy = 0; iy <= ny + 1; iy++){
      double T = 0; for(int ix = 0; ix <= nx + 1; ix++) T += R[1]->GetBinContent(ix, iy);
      double S[3] = {}, N[3] = {}, Nt = 0;
      for(int i = 0; i < 3; i++){ double v = 0; for(int ix = 0; ix <= nx + 1; ix++){ S[i] += R[i + 1]->GetBinContent(ix, iy); v += pow(R[i + 1]->GetBinError(ix, iy), 2); }
        N[i] = (S[i] > 0 && v > 0) ? S[i]*S[i]/v : 0; Nt += N[i]; }
      if(T <= 0 || Nt <= 0) continue;
      for(int ix = 0; ix <= nx + 1; ix++){
        double p = 0, var = 0;
        for(int i = 0; i < 3; i++) if(N[i] > 0){ const double w = N[i]/Nt;
          p += w*R[i + 1]->GetBinContent(ix, iy)/S[i]; var += pow(w*R[i + 1]->GetBinError(ix, iy)/S[i], 2); }
        C->SetBinContent(ix, iy, T*p); C->SetBinError(ix, iy, T*sqrt(var));
      }
    }
    for(TFile *o : {oD, oC}){
      o->cd();
      TH2D *w = (TH2D*) (o == oD ? raw[0] : C)->Clone(Form("h_matchedRecoJetPt_genJetPt_bJets_C%d", c + 1)); w->Write(); delete w;
      for(const char *b : {"h_inclGenJetPt_flavor", "h_inclGenJetPt_inclGenMuonTag_flavor"}){
        TH2D *g = slices(fS[0], Form("%s_C%%d", b), c, Form("%s_C%d", b, c + 1)); g->Write(); delete g; }
    }
    // comparison
    printf("\n== %s: <reco/gen> | RMS | fraction reco < 60 GeV      (Feb, DiJet, MuJet, BJet, combined)\n", cl[c]);
    for(int i = 0; i < 4; i++){ hM[i][c] = new TH1D(Form("m%d_%d", i, c), "", NW, we); hR[i][c] = new TH1D(Form("r%d_%d", i, c), "", NW, we); hM[i][c]->SetDirectory(nullptr); hR[i][c]->SetDirectory(nullptr); }
    double chiM[3] = {}, chiR[3] = {};   // Feb, MuJet, BJet against DiJet
    for(int w = 0; w < NW; w++){
      Mom m[5]; for(int i = 0; i < 4; i++) m[i] = moments(R[i], we[w], we[w + 1]); m[4] = moments(C, we[w], we[w + 1]);
      for(int i = 0; i < 4; i++){ hM[i][c]->SetBinContent(w + 1, m[i].m); hM[i][c]->SetBinError(w + 1, m[i].em); hR[i][c]->SetBinContent(w + 1, m[i].r); hR[i][c]->SetBinError(w + 1, m[i].er); }
      printf("  %3.0f-%3.0f ", we[w], we[w + 1]);
      for(int i = 0; i < 5; i++) printf(" %.3f", m[i].m); printf("  |");
      for(int i = 0; i < 5; i++) printf(" %.3f", m[i].r); printf("  |");
      for(int i = 0; i < 5; i++) printf(" %.3f", m[i].below); printf("\n");
      const int idx[3] = {0, 2, 3};
      for(int k = 0; k < 3; k++){ const Mom &a = m[idx[k]], &d = m[1];
        chiM[k] += pow(a.m - d.m, 2)/(a.em*a.em + d.em*d.em); chiR[k] += pow(a.r - d.r, 2)/(a.er*a.er + d.er*d.er); }
    }
    printf("  chi2 against DiJet over %d windows (mean, RMS): Feb %.1f, %.1f   MuJet %.1f, %.1f   BJet %.1f, %.1f\n", NW, chiM[0], chiR[0], chiM[1], chiR[1], chiM[2], chiR[2]);
  }
  oD->Close(); oC->Close();

  // figure: <reco/gen> (top) and RMS (bottom), classes peripheral to central
  TCanvas *cv = new TCanvas("cv", "", 2000, 1000);
  GridPads g = makeGridPads(cv, 4, 2, 0.07, 0.01, 0.12, 0.08);
  const char *hex[4] = {"#000000", "#0072B2", "#D55E00", "#009E73"};
  const int mk[4] = {markOpenCircle, markFilledCircle, markFilledSquare, markFilledDiamond};
  const char *leg[4] = {"February (jet-tree tag)", "analysis tag, DiJet", "analysis tag, MuJet", "analysis tag, BJet"};
  for(int p = 0; p < 4; p++){
    const int c = 3 - p;
    for(int row = 0; row < 2; row++){
      g.at(p, row)->cd();
      TH1F *fr = gPad->DrawFrame(80., row == 0 ? 0.70 : 0.0, 300., row == 0 ? 1.00 : 0.40); g.styleFrame(fr, p, row, 0.06);
      for(int i = 0; i < 4; i++){ TH1D *h = row == 0 ? hM[i][c] : hR[i][c]; styleH(h, hex[i], mk[i], 1.7); h->SetLineWidth(2); h->Draw("E1 X0 SAME"); }
      if(row == 0) g.text(p, 0, 0.12, Form("PbPb %s", cl[c]), 0.08, 62);
    }
    if(p == 0){ g.at(0, 0)->cd(); TLegend *lg = makeLegend(0.22, 0.03, 0.95, 0.34, 0.058);
      for(int i = 0; i < 4; i++) lg->AddEntry(hM[i][c], leg[i], "pe"); lg->Draw(); }
  }
  cv->cd(); TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.034);
  t.SetTextAlign(31); t.DrawLatex(0.99, 0.02, "gen #it{p}_{T}^{jet} (GeV)");
  t.SetTextAngle(90); t.DrawLatex(0.02, 0.92, "#LTreco / gen#GT"); t.DrawLatex(0.02, 0.50, "RMS of reco / gen");
  g.cmsLabel(cv, "Simulation Internal", "muon-tagged b jets, PYTHIA+HYDJET (5.02 TeV)", 1.2);
  savePdfTight(cv, repo + "/figures/unfolding/bResponse_PbPb_anaMuTag_samples.pdf");
}
