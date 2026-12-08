// Efficiency of the calo-match jet ID (requireCaloJetMatch: a calo jet within
// dR < 0.2 of the PF jet) in MC, versus RECO PF jet pT, for muon-tagged b jets
// and for all jets, in pp and in the four PbPb classes. Written for the PF
// b-jet chain that pairs calo-matched PbPb with plain-PF pp
// (bJetChain_caloJets_PbPb.C("dedicated","caloMatchedPF","PFJets")).
//
// WHY. Every caloMatchedPF scan drops PF jets without a calo partner from every
// reco-jet histogram, the responses included. A muon-tagged b jet's calo
// partner misses the muon and the neutrino, so the ID turns on slowly in PF pT:
// in PYTHIA it keeps 9% of muon-tagged b jets at 50-60 GeV, 56% at 70-80, 86%
// at 90-100, and > 97% only above 120 GeV. Two consequences:
//   pp    the plain-PF data are unfolded with the calo-matched muon-tagged b
//         response (no plain-PF one has that matrix), whose reco axis is missing
//         those jets -> the data/response mismatch makes the unfolding unstable
//         (iterations N = 1 vs 3 differ by 35% at 80-120 GeV).
//   PbPb  data and response are both calo-matched, so the unfolding is
//         consistent, but its truth holds only matched pairs that PASS the ID:
//         the unfolded spectrum is the gen spectrum of ID-passing jets, short
//         by the ID loss that the plain-PF pp side does not have.
//
// DATA DO NOT FOLLOW THE MC. The same ratio in data (h_effData_muTag_*: calo-
// matched / plain-PF SingleMuon, muon-tagged triggered jets of every flavor):
//   pp     far BELOW the MC (0.19 at 80-90 GeV against 0.75): the SingleMuon
//          forest stores calo jets only above ~35 GeV raw (jetCollectionInputs.h)
//   PbPb   far ABOVE the MC (0-10%: 0.76 at 80-90, 50-80%: 0.94, against 0.53 /
//          0.63 in PYTHIA+HYDJET), and in central partly fake-jet rejection
// So the MC eps describes the MC RESPONSE only, not the data. What the chain
// does with it (bJetChain_caloJets_PbPb.C, unfoldBJetSpectrum_caloJets_pp.C):
// both sides unfold with an ID-FREE response, the calo-matched matrix with
// each reco row scaled by 1/eps_MC (the MC's lost jets restored); the pp data
// are plain PF, and the PbPb data are taken as ID-free (data: >= 94% kept at
// 80-90 GeV in 50-80%, inclusive MinBias jets >= 98% above 120 GeV in every
// class). Systematics: +/-50% of the row scaling (both sides), and PbPb data
// divided by eps_data (an upper bound on the genuine-jet loss, since it also
// holds the fake rejection).
//
// DEFINITION. eps = [calo-matched spectrum] / [plain-PF spectrum], each
// normalised to its integral over 150-300 GeV, where the ID is >= 99% efficient
// (and the shapes of the two samples then agree). Reco jet pT, 5 GeV bins.
//   muon-tagged b  h_inclRecoJetPt_inclRecoMuonTag_triggerOn_flavor, |flavor| 5
//                  and 17 (bGS)
//     pp     PYTHIA DiJet pThat-15, 2026-10-06 calo-matched / 2026-02-02 plain
//            (sibling repo). The plain pThat-30 2026-02-25 scan agrees to 0.003.
//     PbPb   PYTHIA+HYDJET MuJet pThat-30, 2026-10-06 calo-matched (ultraFine,
//            slices summed per class) / 2026-02-09 plain (sibling repo, nominal
//            classes). Different hiBin reweighting (the 2026-02-09 scan has
//            hiBinReweight, the 2026-10-06 one not) -- a within-class shape effect.
//   all jets       reco projection of h_matchedRecoJetPt_genJetPt_allJets
//     pp     PYTHIA response 2026-10-06 calo-matched / 2026-09-21 plain manualJEC
//     PbPb   PYTHIA+HYDJET response 2026-10-06 calo-matched (merged to classes) /
//            2026-09-21 plain manualJEC
// The generations differ (February plain vs October calo-matched for the muon-
// tagged b jets); only the shape ratio is used.
// CAVEAT: reweighting by 1/eps(reco) restores the NUMBER of jets per reco bin
// but assumes the lost jets migrate like the survivors (survivors have the
// higher calo response). No sample can test that until a plain-PF muon-tagged b
// response exists; the chain carries +/-50% of the correction as a systematic.
//
// Output  rootFiles/correctionFactors/caloMatchEff.root
//           h_eff_muTagB_pp, h_eff_muTagB_C1..C4, h_eff_incl_pp, h_eff_incl_C1..C4   (MC)
//           h_effData_muTag_pp, h_effData_muTag_C1..C4   (data, all flavors; PbPb:
//             2026-10-06 calo-matched / 2026-09-24 plain SingleMuon -- the plain
//             scan has no mu12 trigger-efficiency correction, a per-muon weight
//             that the 150-300 GeV normalisation largely removes)
//         figures/correctionFactors/caloMatchEff.pdf
//
// Usage: root -l -b -q measureCaloMatchEff.C
// Run from: src/calculateBJetsPerZ/
#include "../../headers/plotting/coarseCent.h"
#include "../../headers/plotting/plotStyle.h"
#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TCanvas.h"
#include "TLatex.h"
#include "TLine.h"
#include "TSystem.h"

namespace cme {

const TString scan = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/";
const TString sib  = "/home/clayton/Analysis/code/bJetMuonTaggingAnalysis/rootFiles/scanningOutput/";
const TString ppMuM = scan + "PYTHIA/PYTHIA_DiJet_manualJEC_caloJetMatched_pThat-15_mu12_pTmu-15to999_tight_vzReweight_jetTrkMaxFilter_removeHYDJETjet0p35CutOnGen_WDecayFilter_genMuTagFix_2026-10-6.root";
const TString ppMuP = sib  + "PYTHIA/latest/PYTHIA_DiJet_pThat-15_mu12_pTmu-15_tight_vzReweight_jetTrkMaxFilter_removeHYDJETjet0p35CutOnGen_2026-2-2.root";
const TString aaMuM = scan + "PYTHIAHYDJET/PYTHIAHYDJET_manualJEC_caloJetMatched_MuJet_pThat-30_mu12_pTmu-15to999_tight_vzReweight_hiBinShift-10_jetTrkMaxFilter_doPThatCorrelationFilterTight_removeUnmatchedJets_WDecayFilter_genMuTagFix_2026-10-6_ultraFineCentBins.root";
const TString aaMuP = sib  + "PYTHIAHYDJET/latest/PYTHIAHYDJET_MuJet_pThat-30_mu12_pTmu-15_tight_mu12TriggerEfficiencyCorrection_vzReweight_hiBinReweight_hiBinShift-10_leadingXjetDumpFilter_jetTrkMaxFilter_removeHYDJETjet0p35CutOnGen_WDecayFilter_2026-2-9.root";
const TString ppRsM = scan + "PYTHIA/PYTHIA_DiJet_response_manualJEC_caloJetMatched_pThat-15_mu12_pTmu-15_tight_jetTrkMaxFilter_doPThatCorrelationFilterTight_2026-10-6.root";
const TString ppRsP = scan + "PYTHIA/PYTHIA_DiJet_response_manualJEC_pThat-15_mu12_pTmu-15_tight_jetTrkMaxFilter_doPThatCorrelationFilterTight_2026-9-21.root";
const TString aaRsM = scan + "PYTHIAHYDJET/PYTHIAHYDJET_response_DiJet_manualJEC_caloJetMatched_anaMuTag_pThat-15_mu12_pTmu-15_tight_vzReweight_hiBinReweight_hiBinShift-10_jetTrkMaxFilter_doPThatCorrelationFilterTight_2026-10-6_ultraFineCentBins.root";
const TString aaRsP = scan + "PYTHIAHYDJET/PYTHIAHYDJET_response_DiJet_manualJEC_pThat-15_mu12_pTmu-15_tight_vzReweight_hiBinReweight_hiBinShift-10_jetTrkMaxFilter_doPThatCorrelationFilterTight_2026-9-21.root";
const TString ppDatM = scan + "pp/pp_SingleMuon_manualJEC_caloJetMatched_mu12_pTmu-15to999_tight_deltaR-40_mu12TriggerEfficiencyCorrection_jetTrkMaxFilter_WDecayFilter_2026-10-6.root";
const TString ppDatP = scan + "pp/pp_SingleMuon_manualJEC_mu12_pTmu-15to999_tight_deltaR-40_mu12TriggerEfficiencyCorrection_jetTrkMaxFilter_WDecayFilter_2026-10-6.root";
const TString aaDatM = scan + "PbPb/PbPb_SingleMuon_manualJEC_caloJetMatched_mu12_pTmu-15to999_tight_mu12TriggerEfficiencyCorrection_jetTrkMaxFilter_WDecayFilter_2026-10-6_ultraFineCentBins.root";
const TString aaDatP = scan + "PbPb/PbPb_SingleMuon_manualJEC_mu12_pTmu-15to999_tight_jetTrkMaxFilter_WDecayFilter_2026-9-24_ultraFineCentBins.root";
const TString outRoot = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/correctionFactors/caloMatchEff.root";
const TString outFig  = "/home/clayton/Analysis/code/bJetRaaAnalysis/figures/correctionFactors/caloMatchEff.pdf";

const double normLo = 150., normHi = 300., effLo = 20., effHi = 500.;

// b-flavor (|flavor| 5, and 17 = gluon-splitting b) projection of a pT x flavor histogram
TH1D* bProj(TH2D *h, const char *name)
{
  TH1D *p = nullptr;
  for(double fl : {5., -5., 17.}){
    int iy = h->GetYaxis()->FindBin(fl);
    TH1D *q = h->ProjectionX(Form("%s_%d", name, iy), iy, iy);
    if(!p){ p = (TH1D*) q->Clone(name); p->SetDirectory(nullptr); } else p->Add(q);
    delete q;
  }
  return p;
}

// calo-matched / plain, both normalised over [normLo, normHi]; 5 GeV bins in [effLo, effHi]
TH1D* effRatio(TH1D *m, TH1D *p, const char *name, const char *title)
{
  double nm = m->Integral(m->FindBin(normLo + 1e-6), m->FindBin(normHi - 1e-6));
  double np = p->Integral(p->FindBin(normLo + 1e-6), p->FindBin(normHi - 1e-6));
  const int nb = (int)((effHi - effLo)/5. + 0.5);
  TH1D *r = new TH1D(name, title, nb, effLo, effHi); r->SetDirectory(nullptr);
  for(int i = 1; i <= nb; i++){
    double lo = r->GetBinLowEdge(i), hi = lo + 5., em, ep;
    double vm = m->IntegralAndError(m->FindBin(lo + 1e-6), m->FindBin(hi - 1e-6), em)/nm;
    double vp = p->IntegralAndError(p->FindBin(lo + 1e-6), p->FindBin(hi - 1e-6), ep)/np;
    if(vp <= 0. || vm <= 0.) continue;
    em /= nm; ep /= np;
    r->SetBinContent(i, vm/vp);
    r->SetBinError(i, vm/vp*sqrt(pow(em/vm, 2) + pow(ep/vp, 2)));
  }
  return r;
}

TH2D* get2(TFile *f, const char *n){ TH2D *h = nullptr; f->GetObject(n, h); if(!h) printf("ERROR: %s missing in %s\n", n, f->GetName()); return h; }

} // namespace cme
using namespace cme;

void measureCaloMatchEff()
{
  initPlotStyle();
  TFile *fPM = TFile::Open(ppMuM), *fPP = TFile::Open(ppMuP), *fAM = TFile::Open(aaMuM), *fAP = TFile::Open(aaMuP);
  TFile *rPM = TFile::Open(ppRsM), *rPP = TFile::Open(ppRsP), *rAM = TFile::Open(aaRsM), *rAP = TFile::Open(aaRsP);
  for(TFile *f : {fPM, fPP, fAM, fAP, rPM, rPP, rAM, rAP}) if(!f || f->IsZombie()){ printf("ERROR: cannot open an input\n"); return; }

  const char *muName = "h_inclRecoJetPt_inclRecoMuonTag_triggerOn_flavor";
  TH1D *eB[5], *eI[5];   // [0] pp, [1..4] C1..C4
  {
    TH2D *m = get2(fPM, muName), *p = get2(fPP, muName); if(!m || !p) return;
    TH1D *bm = bProj(m, "bm_pp"), *bp = bProj(p, "bp_pp");
    eB[0] = effRatio(bm, bp, "h_eff_muTagB_pp", "calo-match ID efficiency, muon-tagged b jets, pp;reco #it{p}_{T}^{jet} [GeV];efficiency");
    TH2D *rm = get2(rPM, "h_matchedRecoJetPt_genJetPt_allJets"), *rp = get2(rPP, "h_matchedRecoJetPt_genJetPt_allJets"); if(!rm || !rp) return;
    eI[0] = effRatio(rm->ProjectionX("im_pp"), rp->ProjectionX("ip_pp"), "h_eff_incl_pp", "calo-match ID efficiency, all jets, pp;reco #it{p}_{T}^{jet} [GeV];efficiency");
  }
  for(int c = 1; c <= 4; c++){
    TH2D *m = coarseSum2(fAM, muName, c - 1, "aaMuM"), *p = get2(fAP, Form("%s_C%d", muName, c)); if(!m || !p) return;
    TH1D *bm = bProj(m, Form("bm_C%d", c)), *bp = bProj(p, Form("bp_C%d", c));
    eB[c] = effRatio(bm, bp, Form("h_eff_muTagB_C%d", c), Form("calo-match ID efficiency, muon-tagged b jets, PbPb %s;reco #it{p}_{T}^{jet} [GeV];efficiency", coarseLabel[c-1]));
    TH2D *rm = coarseSum2(rAM, "h_matchedRecoJetPt_genJetPt_allJets", c - 1, "aaRsM"), *rp = get2(rAP, Form("h_matchedRecoJetPt_genJetPt_allJets_C%d", c)); if(!rm || !rp) return;
    eI[c] = effRatio(rm->ProjectionX(Form("im_C%d", c)), rp->ProjectionX(Form("ip_C%d", c)), Form("h_eff_incl_C%d", c),
                  Form("calo-match ID efficiency, all jets, PbPb %s;reco #it{p}_{T}^{jet} [GeV];efficiency", coarseLabel[c-1]));
  }

  // data, all flavors
  TH1D *eD[5];
  {
    TFile *dM = TFile::Open(ppDatM), *dP = TFile::Open(ppDatP), *aM = TFile::Open(aaDatM), *aP = TFile::Open(aaDatP);
    for(TFile *f : {dM, dP, aM, aP}) if(!f || f->IsZombie()){ printf("ERROR: cannot open a data input\n"); return; }
    const char *dn = "h_inclRecoJetPt_inclRecoMuonTag_triggerOn";
    TH1D *m = nullptr, *p = nullptr; dM->GetObject(dn, m); dP->GetObject(dn, p); if(!m || !p) return;
    eD[0] = effRatio(m, p, "h_effData_muTag_pp", "calo-matched / plain, muon-tagged jets, pp data;reco #it{p}_{T}^{jet} [GeV];ratio");
    for(int c = 1; c <= 4; c++)
      eD[c] = effRatio(coarseSum1(aM, dn, c - 1, "dM"), coarseSum1(aP, dn, c - 1, "dP"), Form("h_effData_muTag_C%d", c),
                       Form("calo-matched / plain, muon-tagged jets, PbPb %s data;reco #it{p}_{T}^{jet} [GeV];ratio", coarseLabel[c-1]));
  }

  const char *sysL[5] = {"pp", "0-10%", "10-30%", "30-50%", "50-80%"};
  printf("\ncalo-match ID efficiency vs reco PF jet pT (normalised to 1 over %.0f-%.0f GeV)\n%-9s", normLo, normHi, "reco pT");
  for(int s = 0; s < 5; s++) printf("   muTagB %-6s", sysL[s]);
  for(int s = 0; s < 5; s++) printf("   all %-6s", sysL[s]);
  printf("\n");
  for(double lo = 40.; lo < 160.; lo += 10.){
    printf("%3.0f-%-3.0f  ", lo, lo + 10.);
    for(TH1D **e : {eB, eI}) for(int s = 0; s < 5; s++){
      int b1 = e[s]->FindBin(lo + 1e-6), b2 = e[s]->FindBin(lo + 5. + 1e-6);
      printf("   %13.3f", 0.5*(e[s]->GetBinContent(b1) + e[s]->GetBinContent(b2)));
    }
    printf("\n");
  }

  gSystem->mkdir(gSystem->DirName(outRoot), kTRUE);
  TFile *fo = TFile::Open(outRoot, "recreate");
  for(int s = 0; s < 5; s++){ eB[s]->Write(); eI[s]->Write(); eD[s]->Write(); }
  printf("\ndata, muon-tagged (all flavors), calo-matched / plain\n");
  for(double lo = 60.; lo < 160.; lo += 10.){
    printf("%3.0f-%-3.0f  ", lo, lo + 10.);
    for(int s = 0; s < 5; s++){ int b1 = eD[s]->FindBin(lo + 1e-6), b2 = eD[s]->FindBin(lo + 5. + 1e-6); printf("   %8.3f", 0.5*(eD[s]->GetBinContent(b1) + eD[s]->GetBinContent(b2))); }
    printf("\n");
  }
  TNamed("info", Form("calo-match ID efficiency = calo-matched / plain-PF reco spectrum shape, normalised over %.0f-%.0f GeV; "
                      "muTagB: %s / %s (pp), %s / %s (PbPb); incl: %s / %s (pp), %s / %s (PbPb). See measureCaloMatchEff.C.",
                      normLo, normHi, gSystem->BaseName(ppMuM.Data()), gSystem->BaseName(ppMuP.Data()), gSystem->BaseName(aaMuM.Data()), gSystem->BaseName(aaMuP.Data()),
                      gSystem->BaseName(ppRsM.Data()), gSystem->BaseName(ppRsP.Data()), gSystem->BaseName(aaRsM.Data()), gSystem->BaseName(aaRsP.Data()))).Write();
  fo->Close();
  printf("written %s\n", outRoot.Data());

  // figure: muon-tagged b (left), all jets (right); pp and the four classes
  TCanvas *cv = new TCanvas("cv", "", 1650, 480);
  cv->Divide(3, 1, 0.001, 0.001);
  const int mk[5] = {markFilledCircle, markFilledSquare, markFilledDiamond, markOpenCircle, markOpenSquare};
  for(int p = 0; p < 3; p++){
    cv->cd(p + 1);
    gPad->SetLeftMargin(0.13); gPad->SetRightMargin(0.03); gPad->SetTopMargin(0.08); gPad->SetBottomMargin(0.13);
    TH1F *fr = gPad->DrawFrame(40., 0., 250., 1.25);
    fr->GetXaxis()->SetTitle("reco PF #it{p}_{T}^{jet} [GeV]"); fr->GetYaxis()->SetTitle("calo-match ID efficiency");
    TLine *one = new TLine(40., 1., 250., 1.); one->SetLineStyle(7); one->SetLineColor(kGray+2); one->Draw();
    TLegend *lg = makeLegend(0.55, 0.17, 0.95, 0.47, 0.042);
    for(int s = 0; s < 5; s++){
      TH1D *h = (TH1D*) (p == 0 ? eB[s] : p == 1 ? eI[s] : eD[s])->Clone(Form("draw_%d_%d", p, s));
      styleH(h, okabeHex[s == 0 ? 0 : s + 1], mk[s], 0.9);
      h->GetXaxis()->SetRangeUser(40., 250.);
      h->Draw("E1 X0 same");
      lg->AddEntry(h, p == 2 ? (s == 0 ? "pp data" : Form("PbPb %s data", sysL[s])) : (s == 0 ? "pp (PYTHIA)" : Form("PbPb %s (PYTHIA+HYDJET)", sysL[s])), "pe");
    }
    lg->Draw();
    TLatex la; la.SetNDC(); la.SetTextFont(42); la.SetTextSize(0.048);
    la.DrawLatex(0.15, 0.935, p == 0 ? "MC: muon-tagged b jets (calo-matched / plain PF)" : p == 1 ? "MC: all jets (calo-matched / plain PF)" : "data: muon-tagged jets (calo-matched / plain PF)");
  }
  gSystem->mkdir(gSystem->DirName(outFig), kTRUE);
  savePdfTight(cv, outFig);
}
