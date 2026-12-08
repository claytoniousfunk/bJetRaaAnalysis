// Calo-jet pT, eta and phi: data against the dijet simulation, per system
// (pp and the four PbPb classes), shapes normalized to unit area, data / MC
// below each panel.
//
// pT     data: the STITCHED spectrum, MinBias + Jet80 + Jet100 (+ Jet60 in pp)
//        spliced as plotStitchedComponents_caloJets.C / calculateJetsPerZ.cc do
//        it (MinBias below 150, Jet80 150-200, Jet100 above 200 GeV), with the
//        mixed-event combinatorial jets (rootFiles/fakeJets, per MinBias event)
//        subtracted from the MinBias part in PbPb, as the chain does.
//        MC: reco jets MATCHED to a gen jet, from the inclusive response scans
//        (PbPb with the centrality reweighting), so no combinatorial jets on
//        either side. In central PbPb the embedded sample's unmatched reco jets
//        outnumber the real ones below ~100 GeV by an order of magnitude, and
//        their HYDJET underlying event is not the data's, so all-jets against
//        all-jets compares the two samples' fakes, not their jets.
//        Both normalized over 100-500 GeV, drawn 50-300; 10 GeV bins.
// eta,   data: the Jet100-triggered sample, all jets above the analysis cut.
// phi    MC: the dijet template scan's jets with reco pT > 100 GeV, where the
//        combinatorial jets are gone. 0.2 eta bins, 20 phi bins.
//
// Output figures/jetKinematics/jetKin_dataVsMC_caloJets_<pp|0to10pct|...>.pdf
// Usage  root -l -b -q plotJetKinematics_dataVsMC_caloJets.C   (from src/plots/jetKinematics/)

#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TCanvas.h"
#include "TPad.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TLine.h"
#include "TSystem.h"
#include "TMath.h"
#include "../../../headers/plotting/coarseCent.h"
#include "../../../headers/plotting/plotStyle.h"
#include "../../../headers/plotting/ratioPanel.h"

const char *dir = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/";
// data: the stitch's pieces
const char *ppMB  = "pp/pp_MinBias_caloJets_manualJEC_mu12_pTmu-15to999_tight_deltaR-40_jetTrkMaxFilter_WDecayFilter_2026-9-29.root";
const char *pp60  = "pp/pp_HighEGJet_caloJets_manualJEC_Jet60HLT_mu12_pTmu-15to999_tight_deltaR-40_jetTrkMaxFilter_WDecayFilter_2026-9-25.root";
const char *pp80  = "pp/pp_HighEGJet_caloJets_manualJEC_Jet80HLT_mu12_pTmu-15to999_tight_deltaR-40_jetTrkMaxFilter_WDecayFilter_2026-9-25.root";
const char *pp100 = "pp/pp_HighEGJet_caloJets_manualJEC_Jet100HLT_mu12_pTmu-15to999_tight_deltaR-40_jetTrkMaxFilter_WDecayFilter_2026-9-25.root";
const char *aaMB  = "PbPb/PbPb_MinBias_Part1_caloJets_manualJEC_mu12_pTmu-15to999_tight_jetTrkMaxFilter_WDecayFilter_2026-9-29_ultraFineCentBins.root";
const char *aa80  = "PbPb/PbPb_HardProbes_caloJets_manualJEC_Jet80HLT_mu12_pTmu-15to999_tight_jetTrkMaxFilter_WDecayFilter_2026-9-19.root";
const char *aa100 = "PbPb/PbPb_HardProbes_caloJets_manualJEC_Jet100HLT_mu12_pTmu-15to999_tight_jetTrkMaxFilter_WDecayFilter_2026-9-20.root";
const char *fakePath = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/fakeJets/fakeJets_caloTowerPUSub.root";
// MC: matched jets (response scans) for pT, the template scans for eta and phi
const char *ppResp = "PYTHIA/PYTHIA_DiJet_response_caloJets_manualJEC_pThat-15_mu12_pTmu-15_tight_jetTrkMaxFilter_2026-9-22.root";
const char *aaResp = "PYTHIAHYDJET/PYTHIAHYDJET_response_DiJet_caloJets_manualJEC_pThat-15_mu12_pTmu-15_tight_vzReweight_hiBinReweight_hiBinShift-10_jetTrkMaxFilter_doPThatCorrelationFilterTight_2026-9-25.root";
const char *ppMC   = "PYTHIA/PYTHIA_DiJet_caloJets_PFflavor_PFbHadNum_manualJEC_pThat-15_mu12_pTmu-15to999_tight_vzReweight_jetTrkMaxFilter_removeHYDJETjet0p35CutOnGen_WDecayFilter_axisSmearScan_genMuTagFix_2026-10-5.root";
const char *aaMC   = "PYTHIAHYDJET/PYTHIAHYDJET_manualJEC_DiJet_caloJets_pThat-15_mu12_pTmu-15to999_tight_vzReweight_hiBinShift-10_jetTrkMaxFilter_doPThatCorrelationFilterTight_WDecayFilter_2026-10-2_ultraFineCentBins.root";
const char *outDir = "/home/clayton/Analysis/code/bJetRaaAnalysis/figures/jetKinematics/";
const double ptNormLo = 100., ptNormHi = 500., ptDrawLo = 50., ptDrawHi = 300., etaPhiPtMin = 100.;
const double mbLo = 130., mbHi = 170., j80lo = 150., j100lo = 200., stHi = 500.;

// a histogram for class ci (-1 = pp): pp plain; PbPb summed over the class's
// slices in an ultraFine file, or the class directly in a coarse one
template<class H> static H* classH(TFile *f, const char *base, int ci, const char *tag){
  H *h = nullptr;
  if(ci < 0){ f->GetObject(base, h); }
  else if(TString(f->GetName()).Contains("ultraFineCentBins")){
    for(int si = coarseSliceLo[ci]; si <= coarseSliceHi[ci]; si++){
      H *s = nullptr; f->GetObject(Form("%s_C%d", base, si), s); if(!s){ h = nullptr; break; }
      if(!h){ h = (H*) s->Clone(Form("%s_%s_%d", base, tag, ci)); h->SetDirectory(nullptr); } else h->Add(s);
    }
    return h;
  }
  else f->GetObject(Form("%s_C%d", base, ci + 1), h);
  if(!h) return nullptr;
  h = (H*) h->Clone(Form("%s_%s_%d", base, tag, ci)); h->SetDirectory(nullptr); return h;
}
static double win(TH1D *h, double lo, double hi){ return h->Integral(h->FindBin(lo + 0.01), h->FindBin(hi - 0.01)); }
// the stitched data spectrum in Jet100-sample units, combinatorial jets subtracted (PbPb)
static TH1D* stitchedPt(int ci, TFile *fMB, TFile *f60, TFile *f80, TFile *f100, TFile *fFake, const char *tag){
  TH1D *mb = classH<TH1D>(fMB, "h_inclRecoJetPt", ci, Form("mb%s", tag)), *vz = classH<TH1D>(fMB, "h_vz", ci, Form("vz%s", tag));
  TH1D *j80 = classH<TH1D>(f80, "h_inclRecoJetPt", ci, Form("j80%s", tag)), *j100 = classH<TH1D>(f100, "h_inclRecoJetPt", ci, Form("j100%s", tag));
  TH1D *j60 = f60 ? classH<TH1D>(f60, "h_inclRecoJetPt", -1, Form("j60%s", tag)) : nullptr;
  if(!mb || !vz || !j80 || !j100 || (f60 && !j60)) return nullptr;
  mb->Scale(1./vz->Integral());                                   // per MinBias event, like the fakes
  if(fFake){ TH1D *fk = nullptr; fFake->GetObject(Form("h_fakeJets_C%d", ci + 1), fk); if(!fk) return nullptr; mb->Add(fk, -1.); }
  j80->Scale(win(j100, j100lo, stHi)/win(j80, j100lo, stHi));
  if(j60){ j60->Scale(win(j80, j80lo, j100lo)/win(j60, j80lo, j100lo)); mb->Scale(win(j60, mbLo, mbHi)/win(mb, mbLo, mbHi)); }
  else mb->Scale(win(j80, mbLo, mbHi)/win(mb, mbLo, mbHi));
  TH1D *st = (TH1D*) j100->Clone(Form("stitched%s", tag)); st->SetDirectory(nullptr);
  for(int b = 1; b <= st->GetNbinsX(); b++){
    double x = st->GetBinCenter(b); TH1D *src = x < j80lo ? mb : (x < j100lo ? j80 : j100);
    st->SetBinContent(b, src->GetBinContent(b)); st->SetBinError(b, src->GetBinError(b));
  }
  return st;
}
static void unitArea(TH1D *h, double lo = -1e9, double hi = 1e9){
  double n = h->Integral(h->FindBin(lo + 1e-6), h->FindBin(hi - 1e-6));
  if(n > 0.) h->Scale(1./n);
}

void plotJetKinematics_dataVsMC_caloJets()
{
  initPlotStyle();
  gSystem->mkdir(outDir, true);
  auto open = [&](const char *rel){ return TFile::Open(Form("%s%s", dir, rel)); };
  TFile *fPMB = open(ppMB), *fP60 = open(pp60), *fP80 = open(pp80), *fP100 = open(pp100), *fPR = open(ppResp), *fPM = open(ppMC);
  TFile *fAMB = open(aaMB), *fA80 = open(aa80), *fA100 = open(aa100), *fAR = open(aaResp), *fAM = open(aaMC);
  TFile *fFake = TFile::Open(fakePath);
  for(TFile *f : {fPMB, fP60, fP80, fP100, fPR, fPM, fAMB, fA80, fA100, fAR, fAM, fFake}) if(!f || f->IsZombie()){ printf("ERROR: an input did not open\n"); return; }

  const char *sysTag[5]   = {"pp", "0to10pct", "10to30pct", "30to50pct", "50to80pct"};
  const char *sysLabel[5] = {"pp", "PbPb 0-10%", "PbPb 10-30%", "PbPb 30-50%", "PbPb 50-80%"};
  const char *obsTitle[3] = {"#it{p}_{T}^{jet} [GeV]", "#eta^{jet}", "#phi^{jet}"};

  for(int s = 0; s < 5; s++){
    const int ci = s - 1;
    const bool pp = (s == 0);
    // data
    TH1D *dPt = pp ? stitchedPt(-1, fPMB, fP60, fP80, fP100, nullptr, sysTag[s]) : stitchedPt(ci, fAMB, nullptr, fA80, fA100, fFake, sysTag[s]);
    TH1D *dEta = classH<TH1D>(pp ? fP100 : fA100, "h_inclRecoJetEta", ci, sysTag[s]), *dPhi = classH<TH1D>(pp ? fP100 : fA100, "h_inclRecoJetPhi", ci, sysTag[s]);
    // MC
    TH2D *R = classH<TH2D>(pp ? fPR : fAR, "h_matchedRecoJetPt_genJetPt_allJets", ci, Form("r%d", s));
    TH2D *mE = classH<TH2D>(pp ? fPM : fAM, "h_inclRecoJetPt_inclRecoJetEta", ci, Form("e%d", s)), *mP = classH<TH2D>(pp ? fPM : fAM, "h_inclRecoJetPt_inclRecoJetPhi", ci, Form("p%d", s));
    if(!dPt || !dEta || !dPhi || !R || !mE || !mP){ printf("ERROR: histograms missing for %s\n", sysLabel[s]); return; }
    const int bCut = mE->GetXaxis()->FindBin(etaPhiPtMin + 1e-6);
    TH1D *m[3] = {R->ProjectionX(Form("mPt_%d", s)), mE->ProjectionY(Form("mEta_%d", s), bCut, mE->GetNbinsX()), mP->ProjectionY(Form("mPhi_%d", s), bCut, mP->GetNbinsX())};
    TH1D *d[3] = {dPt, dEta, dPhi};
    for(TH1D *h : m) h->SetDirectory(nullptr);
    for(int o = 0; o < 3; o++) if(d[o]->GetNbinsX() != m[o]->GetNbinsX() || fabs(d[o]->GetXaxis()->GetXmin() - m[o]->GetXaxis()->GetXmin()) > 1e-6){ printf("ERROR: axis mismatch, %s obs %d\n", sysLabel[s], o); return; }
    const int reb[3] = {2, 10, 5};   // 10 GeV, 0.2, 20 phi bins
    for(int o = 0; o < 3; o++){ d[o]->Rebin(reb[o]); m[o]->Rebin(reb[o]); }
    unitArea(d[0], ptNormLo, ptNormHi); unitArea(m[0], ptNormLo, ptNormHi);
    for(int o = 1; o < 3; o++){ unitArea(d[o]); unitArea(m[o]); }

    TCanvas *cv = new TCanvas(Form("c_%s", sysTag[s]), "", 1500, 620);
    for(int o = 0; o < 3; o++){
      double x1 = o/3., x2 = (o + 1)/3.;
      cv->cd();
      TPad *pT = new TPad(Form("pT_%d_%d", s, o), "", x1, 0.34, x2, 1.), *pB = new TPad(Form("pB_%d_%d", s, o), "", x1, 0., x2, 0.34);
      pT->SetLeftMargin(0.17); pT->SetRightMargin(0.04); pT->SetTopMargin(0.08); pT->SetBottomMargin(0.02);
      pB->SetLeftMargin(0.17); pB->SetRightMargin(0.04); pB->SetTopMargin(0.02); pB->SetBottomMargin(0.34);
      pT->Draw(); pB->Draw();
      pT->cd();
      TH1D *hd = d[o], *hm = m[o];
      styleH(hd, hexData, markFilledCircle, 0.9); styleLine(hm, hexMC, 2);
      TH1D *fr = (TH1D*) hd->Clone(Form("fr_%d_%d", s, o)); fr->Reset(); fr->SetTitle("");
      double ymax = 0., ymin = 1e30;
      for(int b = 1; b <= hd->GetNbinsX(); b++){
        if(o == 0 && (hd->GetBinLowEdge(b) < ptDrawLo - 1e-6 || hd->GetBinLowEdge(b) >= ptDrawHi - 1e-6)) continue;
        for(TH1D *h : {hd, hm}){ if(h->GetBinContent(b) > 0.){ ymax = TMath::Max(ymax, h->GetBinContent(b)); ymin = TMath::Min(ymin, h->GetBinContent(b)); } }
      }
      if(o == 0){ pT->SetLogy(); fr->SetMinimum(0.3*ymin); fr->SetMaximum(30.*ymax); fr->GetXaxis()->SetRangeUser(ptDrawLo, ptDrawHi); }
      else { fr->SetMinimum(0.); fr->SetMaximum(1.8*ymax); }
      fr->GetXaxis()->SetLabelSize(0); fr->GetYaxis()->SetTitle(o == 0 ? "fraction of jets / 10 GeV" : "fraction of jets");
      fr->GetYaxis()->SetTitleSize(0.060); fr->GetYaxis()->SetLabelSize(0.050); fr->GetYaxis()->SetTitleOffset(1.35); fr->GetYaxis()->SetNdivisions(505);
      fr->Draw("AXIS");
      hm->Draw("HIST same"); hd->Draw("E1 X0 same");
      if(o == 0){
        TLegend *lg = makeLegend(0.52, 0.08, 0.93, 0.26, 0.055);   // lower right: the spectrum falls
        lg->AddEntry(hd, "data", "pe"); lg->AddEntry(hm, pp ? "PYTHIA" : "PYTHIA+HYDJET", "l"); lg->Draw();
      }
      TLatex la; la.SetNDC(); la.SetTextFont(42); la.SetTextSize(0.060);
      la.DrawLatex(0.21, 0.84, Form("%s, calo jets", sysLabel[s]));
      la.SetTextSize(0.042);
      if(o == 0){ la.DrawLatex(0.21, 0.77, pp ? "stitched data; matched MC jets" : "stitched data, fakes subtracted; matched MC jets"); la.DrawLatex(0.21, 0.71, "normalized above 100 GeV"); }
      else la.DrawLatex(0.21, 0.77, "Jet100 data, all jets; MC #it{p}_{T} > 100 GeV");

      pB->cd();
      TH1D *r = makeRatio(hd, hm, Form("r_%d_%d", s, o), RatioErr::kBoth);
      styleH(r, hexData, markFilledCircle, 0.9);
      styleRatioAxes(r, obsTitle[o], "data / MC");
      double rmax = 2.;
      for(int b = 1; b <= r->GetNbinsX(); b++){
        if(o == 0 && (r->GetBinLowEdge(b) < ptDrawLo - 1e-6 || r->GetBinLowEdge(b) >= ptDrawHi - 1e-6)) continue;
        if(r->GetBinContent(b) > -900.) rmax = TMath::Max(rmax, 1.15*(r->GetBinContent(b) + r->GetBinError(b)));
      }
      r->SetMinimum(0.); r->SetMaximum(rmax);
      if(o == 0) r->GetXaxis()->SetRangeUser(ptDrawLo, ptDrawHi);
      r->Draw("E1 X0");
      unityLine(o == 0 ? ptDrawLo : r->GetXaxis()->GetXmin(), o == 0 ? ptDrawHi : r->GetXaxis()->GetXmax())->Draw();
      r->Draw("E1 X0 same");
    }
    savePdfTight(cv, Form("%sjetKin_dataVsMC_caloJets_%s.pdf", outDir, sysTag[s]));
    delete cv;
    printf("  %s done\n", sysLabel[s]);
  }
  printf("figures in %s\n", outDir);
}
