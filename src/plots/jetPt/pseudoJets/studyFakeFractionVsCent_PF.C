// Does the combinatorial-jet fraction evolve smoothly with centrality? (2026-10-21, user)
//
// fake / MinBias per 5% slice (ultraFine slices 1-16) in jet-pT windows, from the inputs of
// the PF MBcaloMatched chain:
//   fake     since 2026-11-05 the exact akCs4PF emulation on the mixed-event PF pool (forest-CS
//            scan, h_csJetPt_JEC_C<s>), per event of the mixed-event scan (h_vz_C<s>); before, the
//            random-cone FastJet estimate and its geometry-corrected twin
//   MinBias  the calo-matched 2026-10-06 scan, h_inclRecoJetPt_C<s> per event (h_vz_C<s>)
// both on 5 GeV bins; the leak-subtracted fraction is max(0, fake - 0.026 x MinBias) per bin,
// as the chain subtracts it, then summed over the window. A genuine combinatorial rate grows
// steeply and smoothly toward central collisions at fixed pT.
//
// Output: figures/systematics/fakeJets/fakeFraction_vsCent_PF.pdf
// Usage:  root -l -b -q studyFakeFractionVsCent_PF.C      (from src/plots/jetPt/pseudoJets/)
#include "../../../../headers/plotting/plotStyle.h"
#include "../../../../headers/plotting/gridPads.h"

void studyFakeFractionVsCent_PF(){
  const char *repo = "/home/clayton/Analysis/code/bJetRaaAnalysis";
  TFile *fM = TFile::Open(Form("%s/rootFiles/scanningOuput/PbPb/PbPb_MinBias_Part1_mu12_pTmu-15to999_tight_mu12TriggerEfficiencyCorrection_jetTrkMaxFilter_WDecayFilter_mixedEventPFClustering_fastJetResamples-100_pseudoJetCandPtMin-0.0_caloConstituents_bkgMapOverride_2026-10-29_forestCS_ultraFineCentBins.root", repo));
  TFile *fB = TFile::Open(Form("%s/rootFiles/scanningOuput/PbPb/PbPb_MinBias_Part1_manualJEC_caloJetMatched_mu12_pTmu-15to999_tight_mu12TriggerEfficiencyCorrection_jetTrkMaxFilter_WDecayFilter_2026-10-6_ultraFineCentBins.root", repo));
  if(!fM || !fB){ printf("ERROR: input missing\n"); return; }
  const double fLeak = 0.026;   // the forest-CS plateau (inclusiveJetsPerZSys_PF.C fakeLeakNom); 0.030 for the random cone
  const int NW = 5;
  const double wLo[NW] = {60, 70, 80, 100, 140}, wHi[NW] = {70, 80, 100, 140, 200};
  const char *colH[NW] = {"#D55E00", "#E69F00", "#009E73", "#0072B2", "#000000"};
  const int mk[NW] = {markFilledCircle, markFilledSquare, markFilledDiamond, markOpenCircle, markOpenSquare};
  // forest CS since 2026-11-05: one estimate (both slots the same); the random-cone pair
  // h_fastJetPt_PF_JEC_bkgSub_RC[_geoCorr] of the 2026-8-11 scan before
  const char *base[2] = {"h_csJetPt_JEC", "h_csJetPt_JEC"};

  // [estimate][leak][window] graphs vs centrality
  TGraphErrors *g[2][2][NW];
  for(int e = 0; e < 2; e++) for(int l = 0; l < 2; l++) for(int w = 0; w < NW; w++) g[e][l][w] = new TGraphErrors();
  printf("\n  fake / MinBias (%%), nominal estimate: raw | leak-subtracted\n  slice  cent    ");
  for(int w = 0; w < NW; w++) printf("  %3.0f-%-3.0f      ", wLo[w], wHi[w]);
  printf("\n");
  for(int s = 1; s <= 16; s++){
    TH1D *mb = (TH1D*) fB->Get(Form("h_inclRecoJetPt_C%d", s)), *vb = (TH1D*) fB->Get(Form("h_vz_C%d", s)), *vm = (TH1D*) fM->Get(Form("h_vz_C%d", s));
    if(!mb || !vb || !vm){ printf("ERROR: slice %d missing\n", s); return; }
    const double nB = vb->Integral(), nM = vm->Integral(), cc = 5.*(s - 1) + 2.5;
    printf("  %2d   %2.0f-%-2.0f%% ", s, cc - 2.5, cc + 2.5);
    for(int e = 0; e < 2; e++){
      TH1D *fk = (TH1D*) fM->Get(Form("%s_C%d", base[e], s));
      if(!fk){ printf("ERROR: %s_C%d missing\n", base[e], s); return; }
      for(int w = 0; w < NW; w++){
        double m = 0., m2 = 0., r = 0., r2 = 0., q = 0.;
        for(int b = 1; b <= mb->GetNbinsX(); b++){
          const double x = mb->GetBinCenter(b); if(x < wLo[w] || x > wHi[w]) continue;
          const double mv = mb->GetBinContent(b)/nB, fv = TMath::Max(0., fk->GetBinContent(b))/nM;
          m += mv; m2 += pow(mb->GetBinError(b)/nB, 2);
          r += fv; r2 += pow(fk->GetBinError(b)/nM, 2);
          q += TMath::Max(0., fv - fLeak*mv);
        }
        if(m <= 0.) continue;
        const double fr = r/m, fe = fr*hypot(sqrt(r2)/TMath::Max(r, 1e-30), sqrt(m2)/m), fq = q/m;
        int n = g[e][0][w]->GetN(); g[e][0][w]->SetPoint(n, cc, 100.*fr); g[e][0][w]->SetPointError(n, 0., 100.*fe);
        n = g[e][1][w]->GetN();     g[e][1][w]->SetPoint(n, cc, 100.*fq); g[e][1][w]->SetPointError(n, 0., 100.*sqrt(r2)/m);
        if(e == 0) printf("  %5.1f | %5.1f ", 100.*fr, 100.*fq);
      }
    }
    printf("\n");
  }

  initPlotStyle();
  TCanvas *c = new TCanvas("cFkCent", "", 1500, 700);
  GridPads gp = makeGridPads(c, 2, 1, 0.075, 0.015, 0.15, 0.10);
  TObject *lg[NW] = {nullptr};
  for(int l = 0; l < 2; l++){
    gp.at(l, 0)->cd(); gPad->SetLogy();
    TH1F *fr = gPad->DrawFrame(0., 0.03, 80., 300.); gp.styleFrame(fr, l, 0, 0.055);
    fr->GetXaxis()->SetNdivisions(508); fr->GetXaxis()->SetTickLength(0.015); fr->GetYaxis()->SetTickLength(0.012);
    if(l == 1) fr->GetXaxis()->ChangeLabel(1, -1, 0.);
    if(l == 0){ TLine *ln = new TLine(0., 100.*fLeak, 80., 100.*fLeak); ln->SetLineStyle(2); ln->SetLineColor(kGray+2); ln->SetLineWidth(2); ln->Draw(); }
    for(int w = 0; w < NW; w++){
      TGraphErrors *gr = g[0][l][w];
      const int col = TColor::GetColor(colH[w]);
      gr->SetMarkerStyle(mk[w]); gr->SetMarkerSize(1.4); gr->SetMarkerColor(col); gr->SetLineColor(col); gr->SetLineWidth(2);
      gr->Draw("pz same");
      if(l == 0) lg[w] = gr;
    }
    gp.text(l, 0, 0.08, l == 0 ? "full mixed-event estimate" : Form("%.1f%% leakage removed", 100.*fLeak), 0.055);
    gPad->RedrawAxis();
  }
  gp.at(1, 0)->cd();
  auto padSize = [&](double px){ return px/TMath::Min(gPad->GetAbsWNDC()*c->GetWw(), gPad->GetAbsHNDC()*c->GetWh()); };
  TLegend *l = makeLegend(0.55, 0.58, 0.97, 0.88, padSize(26.));
  for(int w = 0; w < NW; w++) l->AddEntry(lg[w], Form("%.0f-%.0f GeV", wLo[w], wHi[w]), "pe");
  l->Draw();
  gp.titles(c, "Centrality (%)", "Combinatorial / MinBias jets (%)", 0.050, 0.022, 0.035, 0.050);
  gp.cmsLabel(c, "Internal", "PbPb MinBias, #sqrt{#it{s}_{NN}} = 5.02 TeV", 1.2);
  gSystem->mkdir(Form("%s/figures/systematics/fakeJets", repo), true);
  savePdfTight(c, Form("%s/figures/systematics/fakeJets/fakeFraction_vsCent_PF.pdf", repo));
}
