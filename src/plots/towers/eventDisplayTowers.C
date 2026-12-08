// Tower event display of one real event, in the same style as the mixed-event
// display of explainCellMixingArtifact.C, so a genuine jet can be put next to a
// mixed-event "jet" built from a copied tower.
//
// Two figures (figures/towers/):
//   eventDisplay_evt<N>_jet.pdf    eta-phi window (+-0.9) around the event's
//                                  hardest jet: towers, marker area ~ ET, the
//                                  dR = 0.4 cone, and the cone ET split into the
//                                  leading tower and the rest
//   eventDisplay_evt<N>_full.pdf   the whole event, |eta| < 3: every tower, with
//                                  the jets above jetPtMin circled
// Jets are the forest-style tower PU-subtracted ones (towerPUSubtraction.h);
// the forest's own akPu4Calo rawpt of the same jet is printed for reference.
// Raw (subtracted, uncorrected) pT throughout.
//
// Needs FastJet:
//   root -l -b -q -e 'gSystem->AddIncludePath("-I$HOME/Programs/fastjet/include");
//                     gSystem->Load("$HOME/Programs/fastjet/lib/libfastjet.so");'
//        -e '.x eventDisplayTowers.C+(4073)'
// Run from: src/plots/towers/

#include <vector>
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TGraph.h"
#include "TCanvas.h"
#include "TLatex.h"
#include "TEllipse.h"
#include "TPave.h"
#include "TSystem.h"
#include "../../../headers/plotting/plotStyle.h"
#include "../../../headers/functions/towerPUSubtraction.h"

namespace {

void drawTowers(const std::vector<TowerPUInput> &tw, double eta0, double phi0, double wEta, double wPhi,
                const char *hex, double sizeScale)
{
  const int col = TColor::GetColor(hex);
  for(const auto &t : tw){
    double dphi = t.phi - phi0;
    while(dphi >  TMath::Pi()) dphi -= 2. * TMath::Pi();
    while(dphi < -TMath::Pi()) dphi += 2. * TMath::Pi();
    if(std::fabs(t.eta - eta0) > wEta || std::fabs(dphi) > wPhi) continue;
    TGraph *g = new TGraph(1);
    g->SetPoint(0, t.eta, phi0 + dphi);
    g->SetMarkerStyle(markFilledCircle);
    g->SetMarkerColor(col);
    g->SetMarkerSize(0.3 + sizeScale * std::sqrt(t.et));   // area ~ ET
    g->Draw("P SAME");
  }
}

} // namespace

void eventDisplayTowers(Long64_t evt = 4073,
                        const char *path = "/home/clayton/Downloads/HiForestAOD_PbPb_MinBias_withCaloAndFlowJets_withPFAndTowers.root",
                        double jetPtMin = 20.)
{
  initPlotStyle();
  const char *outDir = "../../../figures/towers/";
  gSystem->mkdir(outDir, kTRUE);

  TFile *f = TFile::Open(path);
  if(!f || f->IsZombie()){ printf("ERROR: %s did not open\n", path); return; }
  TTree *tt = nullptr, *te = nullptr, *tj = nullptr;
  f->GetObject("rechitanalyzerpp/tower", tt); f->GetObject("hiEvtAnalyzer/HiTree", te);
  f->GetObject("akPu4CaloJetAnalyzer/t", tj);
  if(!tt || !te){ printf("ERROR: tower or event tree missing\n"); return; }
  static Int_t nT, ie[10000], ip[10000];
  static Float_t et[10000], eta[10000], phi[10000];
  tt->SetBranchAddress("n", &nT); tt->SetBranchAddress("et", et); tt->SetBranchAddress("eta", eta);
  tt->SetBranchAddress("phi", phi); tt->SetBranchAddress("ieta", ie); tt->SetBranchAddress("iphi", ip);
  Int_t hiBin; Float_t vz;
  te->SetBranchAddress("hiBin", &hiBin); te->SetBranchAddress("vz", &vz);
  static Int_t nJ; static Float_t rawpt[500], jeta[500], jphi[500];
  if(tj){ tj->SetBranchAddress("nref", &nJ); tj->SetBranchAddress("rawpt", rawpt);
          tj->SetBranchAddress("jteta", jeta); tj->SetBranchAddress("jtphi", jphi); }
  if(evt < 0 || evt >= tt->GetEntries()){ printf("ERROR: event %lld out of range\n", evt); return; }
  tt->GetEntry(evt); te->GetEntry(evt); if(tj) tj->GetEntry(evt);

  std::vector<TowerPUInput> tw;
  for(int k = 0; k < nT; k++) if(et[k] >= 0.3) tw.push_back({et[k], eta[k], phi[k], ie[k], ip[k]});
  std::vector<TowerPUJet> jets = clusterTowersWithPUSub(tw, 0.4);
  const TowerPUJet *lead = nullptr;
  for(const auto &j : jets) if(std::fabs(j.eta) < 1.6 && (!lead || j.pt > lead->pt)) lead = &j;
  if(!lead){ printf("ERROR: no jet in |eta| < 1.6\n"); return; }

  // forest jet closest to the leading tower jet
  double fPt = -1., bestDR = 0.2;
  if(tj) for(int j = 0; j < nJ; j++){
    const double d = towerPU::dR(jeta[j], jphi[j], lead->eta, lead->phi);
    if(d < bestDR){ bestDR = d; fPt = rawpt[j]; }
  }
  // cone contents
  double coneET = 0., leadET = 0.; int nCone = 0;
  for(const auto &t : tw)
    if(towerPU::dR(t.eta, t.phi, lead->eta, lead->phi) < 0.4){ coneET += t.et; leadET = std::max(leadET, (double)t.et); nCone++; }
  const double cent = hiBin / 2.;
  printf("  event %lld: hiBin %d (%.1f%%), vz %.1f cm, %zu towers above 0.3 GeV\n", evt, hiBin, cent, vz, tw.size());
  printf("  leading jet: %.1f GeV raw (subtracted) at (%.2f, %.2f); forest akPu4Calo rawpt %.1f\n",
         lead->pt, lead->eta, lead->phi, fPt);
  printf("  cone dR < 0.4: %d towers, %.1f GeV ET (before subtraction); leading tower %.1f GeV (%.0f%% of the jet pT)\n",
         nCone, coneET, leadET, 100. * leadET / lead->pt);
  printf("  subtracted pileup on this jet: %.1f GeV\n", lead->pu);

  const char *hexT = "#0072B2";

  // ---- 1. zoom on the leading jet, same window as the mixed-event display ----
  {
    TCanvas *c = new TCanvas("cz", "", 800, 800);
    c->SetLeftMargin(0.13); c->SetBottomMargin(0.12); c->SetRightMargin(0.05); c->SetTopMargin(0.13);
    const double w = 0.9;
    TH1D *fr = new TH1D("frz", "", 10, lead->eta - w, lead->eta + w);
    fr->SetStats(0); fr->SetMinimum(lead->phi - w); fr->SetMaximum(lead->phi + w);
    fr->GetXaxis()->SetTitle("#it{#eta}"); fr->GetYaxis()->SetTitle("#it{#phi}");
    fr->GetXaxis()->SetTitleSize(0.05); fr->GetYaxis()->SetTitleSize(0.05);
    fr->Draw("AXIS");
    drawTowers(tw, lead->eta, lead->phi, w, w, hexT, 1.2);
    TEllipse *cone = new TEllipse(lead->eta, lead->phi, 0.4, 0.4);
    cone->SetFillStyle(0); cone->SetLineStyle(2); cone->SetLineColor(kBlack); cone->Draw();
    TLatex l; l.SetNDC(); l.SetTextSize(0.032);
    l.DrawLatex(0.13, 0.94, Form("PbPb %.0f%%, event %lld: leading jet %.0f GeV raw (forest %.0f)",
                                 cent, evt, lead->pt, fPt));
    l.DrawLatex(0.13, 0.895, "marker area #propto tower #it{E}_{T}; dashed: #DeltaR = 0.4");
    TPave *box = new TPave(0.14, 0.13, 0.82, 0.19, 0, "NDC");
    box->SetFillColor(kWhite); box->SetLineColor(kWhite); box->Draw();
    TLatex k; k.SetNDC(); k.SetTextSize(0.029);
    k.DrawLatex(0.15, 0.15, Form("cone: %d towers, %.0f GeV unsubtracted; leading tower %.0f GeV", nCone, coneET, leadET));
    savePdfTight(c, Form("%seventDisplay_evt%lld_jet.pdf", outDir, evt));
  }

  // ---- 2. whole event ----
  {
    TCanvas *c = new TCanvas("cf", "", 1100, 650);
    c->SetLeftMargin(0.08); c->SetBottomMargin(0.13); c->SetRightMargin(0.03); c->SetTopMargin(0.12);
    TH1D *fr = new TH1D("frf", "", 10, -3., 3.);
    fr->SetStats(0); fr->SetMinimum(-TMath::Pi()); fr->SetMaximum(TMath::Pi());
    fr->GetXaxis()->SetTitle("#it{#eta}"); fr->GetYaxis()->SetTitle("#it{#phi}");
    fr->GetXaxis()->SetTitleSize(0.05); fr->GetYaxis()->SetTitleSize(0.05); fr->GetYaxis()->SetTitleOffset(0.7);
    fr->Draw("AXIS");
    drawTowers(tw, 0., 0., 3., TMath::Pi(), hexT, 0.6);
    TLatex lj; lj.SetTextSize(0.03);
    int nShown = 0;
    for(const auto &j : jets){
      if(j.pt < jetPtMin || std::fabs(j.eta) > 2.6) continue;
      TEllipse *e = new TEllipse(j.eta, j.phi, 0.4, 0.4);
      e->SetFillStyle(0); e->SetLineColor(TColor::GetColor(hexMixed)); e->SetLineWidth(2); e->Draw();
      lj.SetTextColor(TColor::GetColor(hexMixed));
      lj.DrawLatex(j.eta + 0.45, j.phi + 0.35, Form("%.0f GeV", j.pt));
      nShown++;
    }
    TLatex l; l.SetNDC(); l.SetTextSize(0.04);
    l.SetTextSize(0.036);
    l.DrawLatex(0.08, 0.94, Form("PbPb %.0f%%, event %lld: %zu towers above 0.3 GeV", cent, evt, tw.size()));
    l.DrawLatex(0.08, 0.905, Form("circles: jets > %.0f GeV raw (subtracted), labelled with pT", jetPtMin));
    savePdfTight(c, Form("%seventDisplay_evt%lld_full.pdf", outDir, evt));
    printf("  full display: %d jets above %.0f GeV circled\n", nShown, jetPtMin);
  }
}
