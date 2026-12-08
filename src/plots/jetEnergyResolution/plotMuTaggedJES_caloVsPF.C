// Jet energy scale and resolution of MUON-TAGGED b jets against all jets, calo
// vs PF, in pp and the four PbPb classes: why the b-jet chain went back to PF.
// The muon is a PF candidate but leaves little in the calorimeter, so a calo jet
// with a muon inside reconstructs low. The all-jet curves are the control.
//
// Mean and standard deviation of pT^reco / pT^gen per gen window, from the
// matched response maps h_matchedRecoJetPt_genJetPt (X reco, Y gen, 5 GeV bins),
// using reco bin centers. Entries with reco below recoFloor are excluded, the
// same way for both collections. Same-generation scans with the analysis muon
// tag; the PF scans carry the leading muon-tagged jet event weight, which
// reshapes the spectrum and not reco / gen at fixed gen pT.
//
// Figure: figures/jetEnergyResolution/JESJER_muTagged_caloVsPF.pdf
// Usage: root -l -b -q 'plotMuTaggedJES_caloVsPF.C'
// Run from: src/plots/jetEnergyResolution/

#include "../../../headers/plotting/plotStyle.h"
#include "../../../headers/plotting/coarseCent.h"
#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TCanvas.h"
#include "TPad.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TLine.h"
#include <cstdio>
#include <vector>
#include <string>

const char *rp = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/";
const std::vector<std::string> ppCalo = {
  "PYTHIA/PYTHIA_DiJet_response_caloJets_PFflavor_manualJEC_evenEvents_pThat-15_mu12_pTmu-15_tight_jetTrkMaxFilter_doPThatCorrelationFilterTight_2026-10-1.root",
  "PYTHIA/PYTHIA_DiJet_response_caloJets_PFflavor_manualJEC_oddEvents_pThat-15_mu12_pTmu-15_tight_jetTrkMaxFilter_doPThatCorrelationFilterTight_2026-10-1.root"};
const std::vector<std::string> ppPF = {
  "PYTHIA/PYTHIA_DiJet_response_manualJEC_pThat-15_mu12_pTmu-15_tight_jetTrkMaxFilter_doPThatCorrelationFilterTight_leadMuTagEventReweight_2026-10-8.root"};
const std::vector<std::string> phCalo = {
  "PYTHIAHYDJET/PYTHIAHYDJET_response_DiJet_caloJets_PFflavor_manualJEC_anaMuTag_evenEvents_pThat-15_mu12_pTmu-15_tight_vzReweight_hiBinReweight_hiBinShift-10_jetTrkMaxFilter_doPThatCorrelationFilterTight_2026-10-5_ultraFineCentBins.root",
  "PYTHIAHYDJET/PYTHIAHYDJET_response_DiJet_caloJets_PFflavor_manualJEC_anaMuTag_oddEvents_pThat-15_mu12_pTmu-15_tight_vzReweight_hiBinReweight_hiBinShift-10_jetTrkMaxFilter_doPThatCorrelationFilterTight_2026-10-5_ultraFineCentBins.root"};
const std::vector<std::string> phPF = {
  "PYTHIAHYDJET/PYTHIAHYDJET_response_DiJet_manualJEC_anaMuTag_evenEvents_pThat-15_mu12_pTmu-15_tight_vzReweight_hiBinReweight_hiBinShift-10_jetTrkMaxFilter_doPThatCorrelationFilterTight_leadMuTagEventReweight_2026-10-9_ultraFineCentBins.root",
  "PYTHIAHYDJET/PYTHIAHYDJET_response_DiJet_manualJEC_anaMuTag_oddEvents_pThat-15_mu12_pTmu-15_tight_vzReweight_hiBinReweight_hiBinShift-10_jetTrkMaxFilter_doPThatCorrelationFilterTight_leadMuTagEventReweight_2026-10-9_ultraFineCentBins.root"};

const double recoFloor = 20.;
const int nGen = 7;
const double genEdges[nGen + 1] = {60, 80, 100, 120, 150, 200, 300, 500};

// summed map of one class; cls -1 = pp, 0..3 = coarse class; bJets = muon-tagged b, else all jets
TH2D *getMap(const std::vector<std::string> &files, int cls, bool bJets)
{
  TH2D *sum = nullptr;
  for(const std::string &fn : files){
    TFile *f = TFile::Open((std::string(rp) + fn).c_str());
    if(!f || f->IsZombie()){ printf("ERROR: cannot open %s\n", fn.c_str()); return nullptr; }
    int lo = cls < 0 ? 0 : coarseSliceLo[cls], hi = cls < 0 ? 0 : coarseSliceHi[cls];
    for(int s = lo; s <= hi; s++){
      TString name = cls < 0 ? (bJets ? "h_matchedRecoJetPt_genJetPt_bJets_muTagged" : "h_matchedRecoJetPt_genJetPt_allJets")
                             : (bJets ? Form("h_matchedRecoJetPt_genJetPt_bJets_C%d_muTagged", s) : Form("h_matchedRecoJetPt_genJetPt_allJets_C%d", s));
      TH2D *h = (TH2D*) f->Get(name);
      if(!h){ printf("ERROR: %s missing in %s\n", name.Data(), fn.c_str()); return nullptr; }
      if(!sum){ sum = (TH2D*) h->Clone(Form("m_%d_%d_%p", cls, (int) bJets, (void*) &fn)); sum->SetDirectory(nullptr); }
      else sum->Add(h);
    }
    f->Close();
  }
  return sum;
}

// fills mean and sigma of reco / gen per gen window
void moments(TH2D *m, TH1D *hMu, TH1D *hSig)
{
  for(int g = 0; g < nGen; g++){
    double sw = 0., sw2 = 0., sx = 0., sxx = 0.;
    for(int iy = 1; iy <= m->GetNbinsY(); iy++){
      double gen = m->GetYaxis()->GetBinCenter(iy);
      if(gen < genEdges[g] || gen >= genEdges[g + 1]) continue;
      for(int ix = 1; ix <= m->GetNbinsX(); ix++){
        double reco = m->GetXaxis()->GetBinCenter(ix), w = m->GetBinContent(ix, iy);
        if(reco < recoFloor || w <= 0.) continue;
        double r = reco / gen;
        sw += w; sw2 += m->GetBinError(ix, iy) * m->GetBinError(ix, iy); sx += w * r; sxx += w * r * r;
      }
    }
    if(sw <= 0.) continue;
    double mu = sx / sw, sig = sqrt(TMath::Max(0., sxx / sw - mu * mu)), neff = sw * sw / sw2;
    hMu->SetBinContent(g + 1, mu); hMu->SetBinError(g + 1, sig / sqrt(neff));
    hSig->SetBinContent(g + 1, sig); hSig->SetBinError(g + 1, sig / sqrt(2. * neff));
  }
}

void plotMuTaggedJES_caloVsPF()
{
  initPlotStyle();
  // peripheral to central
  const int nP = 5;
  const int cls[nP] = {-1, 3, 2, 1, 0};
  const char *lab[nP] = {"pp", "50-80%", "30-50%", "10-30%", "0-10%"};
  TCanvas *cv = new TCanvas("cvMuJES", "", 1500, 660);
  const double xL = 0.055, xR = 0.01, w = (1. - xL - xR) / nP;
  std::vector<TObject*> keep;

  for(int ip = 0; ip < nP; ip++){
    TH1D *mu[2][2], *sig[2][2];
    for(int c = 0; c < 2; c++) for(int b = 0; b < 2; b++){
      TH2D *m = getMap(cls[ip] < 0 ? (c ? ppPF : ppCalo) : (c ? phPF : phCalo), cls[ip], b);
      if(!m) return;
      mu[c][b]  = new TH1D(Form("mu_%d_%d_%d", ip, c, b), "", nGen, genEdges);
      sig[c][b] = new TH1D(Form("sig_%d_%d_%d", ip, c, b), "", nGen, genEdges);
      moments(m, mu[c][b], sig[c][b]);
      if(b){
        printf("%-7s %-4s mean:", lab[ip], c ? "PF" : "calo");
        for(int g = 1; g <= nGen; g++) printf(" %.3f", mu[c][b]->GetBinContent(g));
        printf("  sigma:");
        for(int g = 1; g <= nGen; g++) printf(" %.3f", sig[c][b]->GetBinContent(g));
        printf("\n");
      }
    }
    for(int row = 0; row < 2; row++){
      cv->cd();
      TPad *p = new TPad(Form("p%d%d", ip, row), "", xL * (ip > 0) + (ip > 0 ? ip * w : 0.), row == 0 ? 0.52 : 0.,
                         xL + (ip + 1) * w, row == 0 ? 1. : 0.52);
      p->SetLeftMargin(ip == 0 ? xL / (xL + w) : 0.); p->SetRightMargin(ip == nP - 1 ? 0.02 : 0.);
      p->SetTopMargin(row == 0 ? 0.13 : 0.); p->SetBottomMargin(row == 0 ? 0. : 0.17);
      p->SetTicks(1, 1); p->SetLogx(false); p->Draw(); p->cd();
      TH1D *fr = new TH1D(Form("fr%d%d", ip, row), "", 1, 60., 295.);
      fr->SetMinimum(row == 0 ? 0.55 : 0.); fr->SetMaximum(row == 0 ? 1.15 : 0.55);
      fr->GetXaxis()->SetTitle("#it{p}_{T}^{gen} (GeV)"); fr->GetYaxis()->SetTitle(row == 0 ? "#LT#it{p}_{T}^{reco} / #it{p}_{T}^{gen}#GT" : "#sigma(#it{p}_{T}^{reco} / #it{p}_{T}^{gen})");
      fr->GetXaxis()->SetTitleSize(0.075); fr->GetXaxis()->SetLabelSize(0.065); fr->GetXaxis()->SetTitleOffset(1.0); fr->GetXaxis()->SetNdivisions(505);
      fr->GetYaxis()->SetTitleSize(ip == 0 ? 0.075 : 0.); fr->GetYaxis()->SetLabelSize(ip == 0 ? 0.065 : 0.); fr->GetYaxis()->SetTitleOffset(1.25); fr->GetYaxis()->SetNdivisions(505);
      fr->Draw("axis");
      if(row == 0){ TLine *l = new TLine(60., 1., 295., 1.); l->SetLineStyle(2); l->SetLineColor(kGray + 2); l->Draw(); }
      for(int c = 0; c < 2; c++) for(int b = 0; b < 2; b++){
        TH1D *h = row == 0 ? mu[c][b] : sig[c][b];
        styleH(h, c ? hexMC : hexCorrected, b ? (c ? markFilledCircle : markFilledSquare) : (c ? markOpenCircle : markOpenSquare), 1.7);
        h->SetLineWidth(3); h->Draw("E1 same");
      }
      TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.075);
      if(row == 0){ t.DrawLatex(ip == 0 ? 0.40 : 0.08, 0.05, lab[ip]); }
      if(row == 1 && ip == 0){
        TLegend *lg = new TLegend(0.32, 0.56, 0.98, 0.98); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.062); lg->SetNColumns(1);         lg->AddEntry(mu[0][1], "calo, #mu-tagged b", "lp"); lg->AddEntry(mu[1][1], "PF, #mu-tagged b", "lp");
        lg->AddEntry(mu[0][0], "calo, all jets", "lp"); lg->AddEntry(mu[1][0], "PF, all jets", "lp");
        lg->Draw();
      }
    }
  }
  cv->cd();
  TLatex tt; tt.SetNDC(); tt.SetTextFont(42); tt.SetTextSize(0.034);
  tt.DrawLatex(xL, 0.955, "PYTHIA (pp), PYTHIA+HYDJET (PbPb)   anti-#it{k}_{T} #it{R} = 0.4, |#eta| < 1.6, #it{p}_{T}^{#mu} > 15 GeV");
  cv->SaveAs("/home/clayton/Analysis/code/bJetRaaAnalysis/figures/jetEnergyResolution/JESJER_muTagged_caloVsPF.pdf");
}
