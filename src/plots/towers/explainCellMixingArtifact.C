// Why the cell-by-cell mixed events make high-pT "fake" jets: they are cores of
// REAL jets from the pool events, copied tower by tower into the mixed event.
//
// Built on the local MinBias forest (tower tree), one centrality range
// (hiBinMin <= hiBin < hiBinMax, 0.5% units; default 0-30%), the same
// pool construction the scan uses: for each event, the next 100 events of the
// class, every geometric cell taken from one pool event at random
// (mixCellByCell). Each pool event is also clustered with the forest-style
// subtraction on its own, and every cell within dRjet of one of its jets above
// jetPtTag is marked "real-jet cell" in that event.
//
// Three figures (figures/towers/):
// File names carry the range, e.g. cellMixing_ratio_0to30pct.pdf.
//   cellMixing_ratio.pdf    mixed / real jet rate vs raw pT, with the default
//                           mixing and with real-jet cells vetoed from the pool
//                           (a vetoed cell is re-drawn from another pool event).
//                           The default ratio levels off instead of falling with
//                           pT; with the veto it falls to zero.
//   cellMixing_jetCellFrac.pdf  for every mixed-event jet, the fraction of the
//                           tower ET within dR < 0.4 of its axis that came from
//                           real-jet cells of the source events, vs jet pT.
//                           Real-jet cells are ~14% of all cells in 0-30% (the
//                           dashed line, measured each run); at high pT they
//                           carry most of the jet.
//   cellMixing_display.pdf  eta-phi map around the hardest mixed-event jet:
//                           towers sized by ET, coloured by whether they were a
//                           real-jet cell in their source event.
//
// Raw (subtracted, uncorrected) pT throughout -- this is about which towers end
// up in a jet, not the jet energy scale.
//
// Needs FastJet:
//   root -l -b -q -e 'gSystem->AddIncludePath("-I$HOME/Programs/fastjet/include");
//                     gSystem->Load("$HOME/Programs/fastjet/lib/libfastjet.so");'
//        -e '.x explainCellMixingArtifact.C+'
// Run from: src/plots/towers/

#include <vector>
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TProfile.h"
#include "TGraph.h"
#include "TCanvas.h"
#include "TLatex.h"
#include "TEllipse.h"
#include "TMarker.h"
#include "TPave.h"
#include "TSystem.h"
#include "../../../headers/plotting/plotStyle.h"
#include "../../../headers/plotting/ratioPanel.h"
#include "../../../headers/functions/towerPUSubtraction.h"

namespace {

struct PoolEvt {
  TowerPUPoolEvent ev;
  std::vector<char> jetCell;     // cell index -> 1 if within dRjet of one of its jets
};

// one mixed event; donor[i] = pool index the i-th tower came from, isJet[i] = it
// was a real-jet cell there. If vetoJetCells, such cells are re-drawn.
std::vector<TowerPUInput> mixWithBookkeeping(const std::vector<PoolEvt> &P, const std::vector<int> &idx,
                                             std::mt19937 &rng, bool vetoJetCells,
                                             std::vector<char> &isJet)
{
  std::vector<TowerPUInput> out; isJet.clear();
  std::uniform_int_distribution<int> pick(0, (int)idx.size() - 1);
  for(const towerPU::Cell &c : towerPU::allCells()){
    const int ci = towerPU::cellIndex(c.ieta, c.iphi);
    const PoolEvt *e = &P[idx[pick(rng)]];
    for(int tries = 0; vetoJetCells && e->jetCell[ci] && tries < 50; tries++) e = &P[idx[pick(rng)]];
    const int k = e->ev.cellToTower[ci];
    if(k >= 0){ out.push_back(e->ev.towers[k]); isJet.push_back(e->jetCell[ci]); }
  }
  return out;
}

} // namespace

void explainCellMixingArtifact(const char *path = "/home/clayton/Downloads/HiForestAOD_PbPb_MinBias_withCaloAndFlowJets_withPFAndTowers.root",
                               int hiBinMax = 60, int nResample = 3,
                               int hiBinMin = 0,
                               double jetPtTag = 10., double dRjet = 0.4)
{
  initPlotStyle();
  const char *outDir = "../../../figures/towers/";
  gSystem->mkdir(outDir, kTRUE);

  TFile *f = TFile::Open(path);
  if(!f || f->IsZombie()){ printf("ERROR: %s did not open\n", path); return; }
  TTree *tt = nullptr, *te = nullptr;
  f->GetObject("rechitanalyzerpp/tower", tt); f->GetObject("hiEvtAnalyzer/HiTree", te);
  if(!tt || !te){ printf("ERROR: tower or event tree missing\n"); return; }
  static Int_t nT, ie[10000], ip[10000];
  static Float_t et[10000], eta[10000], phi[10000];
  tt->SetBranchAddress("n", &nT); tt->SetBranchAddress("et", et); tt->SetBranchAddress("eta", eta);
  tt->SetBranchAddress("phi", phi); tt->SetBranchAddress("ieta", ie); tt->SetBranchAddress("iphi", ip);
  Int_t hiBin; Float_t vz;
  te->SetBranchAddress("hiBin", &hiBin); te->SetBranchAddress("vz", &vz);

  // ---- events of the class, each clustered once to tag its real-jet cells ----
  std::vector<std::vector<TowerPUInput>> evts;
  std::vector<PoolEvt> P;
  long nCellsTagged = 0;
  for(Long64_t i = 0; i < tt->GetEntries(); i++){
    te->GetEntry(i);
    if(std::fabs(vz) > 15. || hiBin >= hiBinMax || hiBin < hiBinMin) continue;
    tt->GetEntry(i);
    std::vector<TowerPUInput> v;
    for(int k = 0; k < nT; k++) if(et[k] >= 0.3) v.push_back({et[k], eta[k], phi[k], ie[k], ip[k]});
    PoolEvt pe;
    for(const auto &t : v) pe.ev.add(t);
    pe.jetCell.assign(towerPU::nCellIndex, 0);
    for(const auto &j : clusterTowersWithPUSub(v, 0.4))
      if(j.pt > jetPtTag)
        for(const auto &c : towerPU::allCells())
          if(towerPU::dR(c.eta, c.phi, j.eta, j.phi) < dRjet){
            char &m = pe.jetCell[towerPU::cellIndex(c.ieta, c.iphi)];
            if(!m){ m = 1; nCellsTagged++; }
          }
    evts.push_back(v);
    P.push_back(std::move(pe));
  }
  const double cellFrac = (double)nCellsTagged / (P.size() * towerPU::allCells().size());
  const TString cls    = Form("%d-%d%%", hiBinMin/2, hiBinMax/2);
  const TString clsTag = Form("_%dto%dpct", hiBinMin/2, hiBinMax/2);
  printf("  %zu events with %d <= hiBin < %d; real-jet cells (jets > %.0f GeV, dR < %.1f): %.1f%% of all cells\n",
         evts.size(), hiBinMin, hiBinMax, jetPtTag, dRjet, 100. * cellFrac);

  // ---- real, mixed, mixed+veto ----
  const double e[] = {10, 15, 20, 25, 30, 40, 60};
  const int ne = sizeof(e)/sizeof(double) - 1;
  TH1D *hR = new TH1D("hR", "", ne, e), *hM = new TH1D("hM", "", ne, e), *hV = new TH1D("hV", "", ne, e);
  TProfile *pJ = new TProfile("pJ", "", ne, e);
  for(TH1D *h : {hR, hM, hV}){ h->Sumw2(); h->SetDirectory(nullptr); }
  pJ->SetDirectory(nullptr);

  std::mt19937 rng(20261001);
  struct Disp { double pt = 0, eta = 0, phi = 0; std::vector<TowerPUInput> t; std::vector<char> j; } best;
  long nMixed = 0;
  for(size_t i = 0; i < evts.size(); i++){
    for(const auto &j : clusterTowersWithPUSub(evts[i], 0.4)) if(std::fabs(j.eta) < 1.6) hR->Fill(j.pt);
    std::vector<int> idx;
    for(int k = 1; k <= 100; k++) idx.push_back((int)((i + k) % evts.size()));
    for(int r = 0; r < nResample; r++){
      nMixed++;
      std::vector<char> isJet;
      std::vector<TowerPUInput> mix = mixWithBookkeeping(P, idx, rng, false, isJet);
      for(const auto &j : clusterTowersWithPUSub(mix, 0.4)){
        if(std::fabs(j.eta) > 1.6) continue;
        hM->Fill(j.pt);
        double sAll = 0., sJet = 0.;
        for(size_t k = 0; k < mix.size(); k++)
          if(towerPU::dR(mix[k].eta, mix[k].phi, j.eta, j.phi) < 0.4){
            sAll += mix[k].et; if(isJet[k]) sJet += mix[k].et;
          }
        if(sAll > 0.) pJ->Fill(j.pt, sJet / sAll);
        if(j.pt > best.pt){ best.pt = j.pt; best.eta = j.eta; best.phi = j.phi; best.t = mix; best.j = isJet; }
      }
      std::vector<char> dummy;
      for(const auto &j : clusterTowersWithPUSub(mixWithBookkeeping(P, idx, rng, true, dummy), 0.4))
        if(std::fabs(j.eta) < 1.6) hV->Fill(j.pt);
    }
  }
  hR->Scale(1. / evts.size()); hM->Scale(1. / nMixed); hV->Scale(1. / nMixed);
  TH1D *rM = makeRatio(hM, hR, "rM", RatioErr::kBoth);
  TH1D *rV = makeRatio(hV, hR, "rV", RatioErr::kBoth);
  printf("  raw pT     mixed/real   veto/real   <jet-cell ET frac> (mixed)\n");
  for(int b = 1; b <= ne; b++)
    printf("  %2.0f-%-5.0f %10.3f %11.3f %12.2f\n", e[b-1], e[b], rM->GetBinContent(b), rV->GetBinContent(b),
           pJ->GetBinContent(b));

  // ---- 1. ratio ----
  {
    TCanvas *c = new TCanvas("c1", "", 800, 700);
    c->SetLeftMargin(0.15); c->SetBottomMargin(0.13); c->SetRightMargin(0.05);
    c->SetLogy();   // the two curves differ by ~2 decades at 25-30 GeV
    styleH(rM, hexMixed, markOpenSquare, 1.2);
    styleH(rV, hexSame, markFilledCircle, 1.2);
    rM->SetTitle("");
    rM->GetXaxis()->SetTitle("raw (subtracted) jet #it{p}_{T} [GeV]");
    rM->GetYaxis()->SetTitle("mixed-event jets / real-event jets");
    rM->GetXaxis()->SetTitleSize(0.05); rM->GetYaxis()->SetTitleSize(0.05);
    rM->GetXaxis()->SetLabelSize(0.042); rM->GetYaxis()->SetLabelSize(0.042);
    rM->GetYaxis()->SetTitleOffset(1.4);
    rM->SetMinimum(1e-4); rM->SetMaximum(20.);
    rM->Draw("E"); rV->Draw("E SAME");
    TLegend *lg = makeLegend(0.42, 0.66, 0.93, 0.80, 0.038);
    lg->AddEntry(rM, "cell-by-cell mixing (as in the scan)", "pl");
    lg->AddEntry(rV, Form("real-jet cells vetoed from the pool"), "pl");
    lg->Draw();
    TLatex l; l.SetNDC(); l.SetTextSize(0.038);
    l.DrawLatex(0.19, 0.87, Form("veto: cells within #DeltaR < %.1f of pool-event jets > %.0f GeV", dRjet, jetPtTag));
    savePdfTight(c, Form("%scellMixing_ratio%s.pdf", outDir, clsTag.Data()));
  }

  // ---- 2. where the mixed jets' energy comes from ----
  {
    TCanvas *c = new TCanvas("c2", "", 800, 700);
    c->SetLeftMargin(0.15); c->SetBottomMargin(0.13); c->SetRightMargin(0.05);
    TH1D *h = pJ->ProjectionX("pJx");
    styleH(h, hexMixed, markOpenSquare, 1.2);
    h->SetTitle("");
    h->GetXaxis()->SetTitle("mixed-event jet raw #it{p}_{T} [GeV]");
    h->GetYaxis()->SetTitle("cone #it{E}_{T} fraction from real-jet cells");
    h->GetXaxis()->SetTitleSize(0.05); h->GetYaxis()->SetTitleSize(0.05);
    h->GetXaxis()->SetLabelSize(0.042); h->GetYaxis()->SetLabelSize(0.042);
    h->GetYaxis()->SetTitleOffset(1.4);
    h->SetMinimum(0.); h->SetMaximum(1.15);
    h->Draw("E");
    TLine *base = new TLine(e[0], cellFrac, e[ne], cellFrac);
    base->SetLineStyle(2); base->SetLineColor(kGray+2); base->Draw();
    TLatex l; l.SetNDC(); l.SetTextSize(0.038);
    l.DrawLatex(0.19, 0.87, "towers within #DeltaR < 0.4 of the jet axis");
    l.SetTextColor(kGray+2);
    l.DrawLatex(0.50, 0.18, Form("dashed: real-jet cells are %.0f%% of all cells", 100. * cellFrac));
    savePdfTight(c, Form("%scellMixing_jetCellFrac%s.pdf", outDir, clsTag.Data()));
  }

  // ---- 3. display of the hardest mixed-event jet ----
  {
    TCanvas *c = new TCanvas("c3", "", 800, 800);
    c->SetLeftMargin(0.13); c->SetBottomMargin(0.12); c->SetRightMargin(0.05); c->SetTopMargin(0.09);
    const double w = 0.9;
    TH1D *fr = new TH1D("frDisp", "", 10, best.eta - w, best.eta + w);
    fr->SetStats(0); fr->SetMinimum(best.phi - w); fr->SetMaximum(best.phi + w);
    fr->GetXaxis()->SetTitle("#it{#eta}"); fr->GetYaxis()->SetTitle("#it{#phi}");
    fr->GetXaxis()->SetTitleSize(0.05); fr->GetYaxis()->SetTitleSize(0.05);
    fr->Draw("AXIS");
    const int cJet = TColor::GetColor(hexMixed), cUE = TColor::GetColor("#56B4E9");
    double etJet = 0., etUE = 0.;
    for(size_t k = 0; k < best.t.size(); k++){
      double dphi = best.t[k].phi - best.phi;
      while(dphi >  TMath::Pi()) dphi -= 2. * TMath::Pi();
      while(dphi < -TMath::Pi()) dphi += 2. * TMath::Pi();
      const double deta = best.t[k].eta - best.eta;
      if(std::fabs(deta) > w || std::fabs(dphi) > w) continue;
      if(std::sqrt(deta*deta + dphi*dphi) < 0.4){ if(best.j[k]) etJet += best.t[k].et; else etUE += best.t[k].et; }
      TGraph *g = new TGraph(1);
      g->SetPoint(0, best.eta + deta, best.phi + dphi);
      g->SetMarkerStyle(markFilledCircle);
      g->SetMarkerColor(best.j[k] ? cJet : cUE);
      g->SetMarkerSize(0.3 + 1.2 * std::sqrt(best.t[k].et));   // area ~ ET
      g->Draw("P SAME");
    }
    TEllipse *cone = new TEllipse(best.eta, best.phi, 0.4, 0.4);
    cone->SetFillStyle(0); cone->SetLineStyle(2); cone->SetLineColor(kBlack); cone->Draw();
    // key drawn by hand: a TLegend over this AXIS-only frame did not render its markers
    TPave *box = new TPave(0.14, 0.13, 0.82, 0.23, 0, "NDC");
    box->SetFillColor(kWhite); box->SetLineColor(kWhite); box->Draw();
    TMarker *mj = new TMarker(0.17, 0.205, markFilledCircle); mj->SetNDC(); mj->SetMarkerColor(cJet); mj->SetMarkerSize(1.6); mj->Draw();
    TMarker *mu = new TMarker(0.17, 0.155, markFilledCircle); mu->SetNDC(); mu->SetMarkerColor(cUE);  mu->SetMarkerSize(1.6); mu->Draw();
    TLatex k; k.SetNDC(); k.SetTextSize(0.032); k.SetTextAlign(12);
    k.DrawLatex(0.20, 0.205, Form("real-jet cell in its source event (%.0f GeV in cone)", etJet));
    k.DrawLatex(0.20, 0.155, Form("background cell (%.0f GeV in cone)", etUE));
    TLatex l; l.SetNDC(); l.SetTextSize(0.036);
    l.SetTextSize(0.032);
    l.DrawLatex(0.13, 0.94, "marker area #propto tower #it{E}_{T}; dashed: #DeltaR = 0.4");
    savePdfTight(c, Form("%scellMixing_display%s.pdf", outDir, clsTag.Data()));
    printf("\n  display: mixed jet %.1f GeV at (%.2f, %.2f); cone ET %.1f from real-jet cells, %.1f from background\n",
           best.pt, best.eta, best.phi, etJet, etUE);
  }
  printf("  figures in %s\n", outDir);
}
