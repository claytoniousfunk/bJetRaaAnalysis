// Double ratio R_Z(b) / R_Z(incl) WITHOUT UNFOLDING (reco jet pT on both sides), against the unfolded nominal,
// PF MBcaloMatched, Bayes (2026-11-19, user: "make the RZ(b) / RZ(incl) without unfolding"). PF counterpart of
// checkNoUnfold_caloJets_PbPb.C, in the layout of plotBJetRZ_2DvsNominal_PF.C: 1x4 shared-border row peripheral
// (left) to central (right), double ratio on top, reco / unfolded below.
//
// Reco-level ingredients, each the measured (unfolding input) spectrum of the chain run named by chainTag:
//   b     PbPb: bJetPt_meas_<cls> of bJetChain_PFJets_PbPb_dedicatedPurity<chainTag>.root (muon-tagged x purity);
//         pp:   h_bJetPt_measured of unfoldedBJetSpectrum_PFJets_pp<chainTag>.root (turn-on corrected, x purity).
//         Each times the chain's own per-bin factor bJetsPerZ / unfolded = 1 / (muon SF x tag frequency x N_Z x
//         bin width), so every constant is the chain's. The tag frequency is on the gen axis; in PbPb / pp it
//         cancels except for the muon-efficiency factor muEff[c] / 0.9708 (f_PbPb = f_pp x muEff / 0.9708).
//   incl  h_jeuDataMeas_<sys> of the chain's inclusive file (the TNamed inclusiveSource): the stitched,
//         fake-subtracted measured spectrum the inclusive unfolding starts from, summed into the b-jet bins,
//         / N_Z (published, CMS_ZYield_5p02TeV.h, as the chain) / bin width.
// N_Z cancels in b / incl. Error bars on the reco points: statistical (+) purity-fit error (it is inside
// bJetPt_meas), inclusive statistical; the unfolded points carry stat. bars and total-systematic boxes.
// 4th argument q (2026-11-19, user: "show R_Z(b) and R_Z(incl) separately without unfolding"): "bOverIncl"
// (default), "b" = R_Z(b), "incl" = R_Z(incl), each against its unfolded nominal (b: the results file; incl: the
// inclusive results file symlinked under the same fileTag, b-jet axis). For R_Z alone N_Z does not cancel, but it
// is the same published N_Z on both series, so reco / unfolded is unaffected; the normalization (N_Z) uncertainty
// is not drawn.
// MC OVERLAY (2026-11-19, user: "add the same values from MC to compare"; 7th arg withMC, default true): the
// same quantity at MC gen level (= what a perfect unfolding returns, ~1 with no quenching) and MC reco level,
// from the chain's own simulation responses (dnu::mcLevels), and MC reco / gen in the lower panel against the
// data's not unfolded / unfolded. In MC no Z: normalized per event through the gen-jet yield above 100 GeV.
// Figure: figures/fullChain_PF_MBcaloMatched/14_fileTag/{doubleRatio,bJetRZ,inclRZ}_noUnfold<chainTag>.pdf
// Usage, from src/calculateBJetsPerZ/:  root -l -b -q plotDoubleRatio_noUnfold_PF.C
//   R_Z(b), R_Z(incl):  root -l -b -q 'plotDoubleRatio_noUnfold_PF.C("_csvV2_2D7bins_nIterOpt","_noFlatJEU_fakeGeoOnly_csvV2_2D7bins_nIterOpt_noRecoFloor_normSep_noStitch",80.,200.,"b")'  (and "incl")
#include "TFile.h"
#include "TH1D.h"
#include "TNamed.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLine.h"
#include "TLatex.h"
#include "TBox.h"
#include "../../headers/plotting/plotStyle.h"
#include "../../headers/plotting/gridPads.h"
#include "../../headers/plotting/coarseCent.h"
#include "../../headers/publishedData/CMS_ZYield_5p02TeV.h"
#include "../../headers/functions/clipResponseOutliers.h"   // MC b responses, as the chain
#include "../../headers/functions/jerSmear.h"               // MC responses at the chain's nominal JER
#include "../../headers/functions/jetCollectionInputs.h"    // ppRespFilesPFJets, phRespPathPFJets (b responses)
#include <vector>

namespace dnu {
// sum a fine spectrum into the bins of ax (each edge must be a fine-bin boundary), errors in quadrature
TH1D* toAxis(TH1D *h, TH1D *ax, const char *name){
  TH1D *o = (TH1D*) ax->Clone(name); o->Reset(); o->SetDirectory(nullptr);
  for(int b = 1; b <= ax->GetNbinsX(); b++){
    const double lo = ax->GetBinLowEdge(b), hi = ax->GetXaxis()->GetBinUpEdge(b);
    const int i1 = h->FindBin(lo + 1e-6), i2 = h->FindBin(hi - 1e-6);
    if(std::fabs(h->GetBinLowEdge(i1) - lo) > 1e-6 || std::fabs(h->GetXaxis()->GetBinUpEdge(i2) - hi) > 1e-6)
      printf("WARNING: %s edge %.0f-%.0f not on the fine axis\n", name, lo, hi);
    double e; const double v = h->IntegralAndError(i1, i2, e);
    o->SetBinContent(b, v); o->SetBinError(b, e);
  }
  return o;
}

// ---- MC counterpart (2026-11-19, user: "add the same values from MC to compare") ----
// Per system the chain's own simulation responses, projected: reco = reco projection of the matched
// response, gen = its gen projection (the chain's unfolding truth). Inclusive: pp PYTHIA 2026-8-3,
// PbPb the 2026-10-06 calo-matched PYTHIA+HYDJET ultraFine response (slices summed), as
// inclusiveJetsPerZSys_PF.C in MBcaloMatched mode. b: the muon-tagged b responses of the chain (pp the
// 2026-11-12 anaMuTag rescan even + odd, PbPb the February sibling-repo scan), outliers clipped (K = 100)
// as the chain does; JER as the chain's nominal scheme (jerSmear::nominal). Both b levels are divided by
// the MC tag frequency f = tagged matched gen b / all gen b (|flavor| 5; pp: matched gen b, see below) on the gen axis, as the data are
// by theirs, so gen = all gen b jets and reco = tagged reco b jets / f.
// NORMALIZATION: the response files have no event count. Each PYTHIA+HYDJET event holds one embedded
// PYTHIA hard scatter, so the gen-jet yield per event does not depend on centrality (checked in
// plotMCRAA_unfoldingEffect.C); every sample is divided by its total gen-jet yield above 100 GeV (all
// flavors), which stands for the event count. So R_MC(gen) ~ 1 by construction (no quenching in MC), and
// the MC reco / gen is independent of the normalization.
struct MCLevels { TH1D *reco = nullptr, *gen = nullptr; };
TH2D* getSum(TFile *f, const char *base, int cls, bool ultraFine, const char *tag){   // cls 0 = pp file, 1..4
  TH2D *s = nullptr;
  if(cls == 0 || !ultraFine){
    TH2D *h = nullptr; f->GetObject(cls == 0 ? base : Form("%s_C%d", base, cls), h);
    if(h){ s = (TH2D*) h->Clone(tag); s->SetDirectory(nullptr); }
    return s;
  }
  for(int si = coarseSliceLo[cls-1]; si <= coarseSliceHi[cls-1]; si++){
    TH2D *h = nullptr; f->GetObject(Form("%s_C%d", base, si), h);
    if(!h) continue;
    if(!s){ s = (TH2D*) h->Clone(tag); s->SetDirectory(nullptr); } else s->Add(h);
  }
  return s;
}
// gen pT projection of a (pT, flavor) map, flavor values in fl (empty = all)
TH1D* flavPt(TH2D *H, std::vector<int> fl, const char *name){
  TH1D *o = H->ProjectionX(name, 1, H->GetNbinsY()); o->SetDirectory(nullptr);
  if(fl.empty()) return o;
  o->Reset();
  for(int v : fl){ const int j = H->GetYaxis()->FindBin(v + 0.01);
    TH1D *p = H->ProjectionX(Form("%s_f%d", name, v), j, j); o->Add(p); delete p; }
  return o;
}
// matchedPP (pp b only): all gen b and the normalization from the MATCHED gen projections
// (h_matchedRecoJetPt_genJetPt_bJets / _allJets), as correctMuonTagFrequency_caloJets_pp.C: the 2026-11-12
// pp rescan's h_inclGenJetPt_flavor carries low-pThat weight outliers (N_eff 46-610 in 10 GeV bins at
// 80-210 GeV); matched / all gen b = 0.99-1.00 in its clean bins.
MCLevels mcLevels(TFile *const *fs, int nf, const char *respName, int cls, bool ultraFine, bool isB, TH1D *ax, const char *tag, bool matchedPP = false){
  MCLevels L;
  TH2D *R = nullptr, *G = nullptr, *MB = nullptr;
  for(int i = 0; i < nf; i++){
    TH2D *r = getSum(fs[i], respName, cls, ultraFine, Form("mcR_%s_%d", tag, i));
    TH2D *g = getSum(fs[i], matchedPP ? "h_matchedRecoJetPt_genJetPt_allJets" : "h_inclGenJetPt_flavor", cls, ultraFine, Form("mcG_%s_%d", tag, i));
    TH2D *mb = matchedPP ? getSum(fs[i], "h_matchedRecoJetPt_genJetPt_bJets", cls, ultraFine, Form("mcMB_%s_%d", tag, i)) : nullptr;
    if(!r || !g || (matchedPP && !mb)){ printf("ERROR: MC %s / gen normalization missing (%s)\n", respName, tag); return L; }
    if(!R){ R = r; G = g; MB = mb; } else { R->Add(r); G->Add(g); delete r; delete g; if(mb){ MB->Add(mb); delete mb; } }
  }
  if(isB) clipResponseOutliers(R, 100., false, tag);
  { TH2D *sm = jerSmear::nominal(R, Form("mcRjer_%s", tag)); delete R; R = sm; }
  TH1D *all = matchedPP ? G->ProjectionY(Form("mcAll_%s", tag), 1, G->GetNbinsX()) : flavPt(G, {}, Form("mcAll_%s", tag));
  all->SetDirectory(nullptr);
  const double norm = all->Integral(all->FindBin(100. + 1e-6), all->GetNbinsX());
  TH1D *rFine = R->ProjectionX(Form("mcRecoF_%s", tag), 1, R->GetNbinsY()); rFine->SetDirectory(nullptr);
  TH1D *gFine = R->ProjectionY(Form("mcGenF_%s", tag), 1, R->GetNbinsX()); gFine->SetDirectory(nullptr);
  L.reco = toAxis(rFine, ax, Form("mcReco_%s", tag));
  L.gen  = toAxis(gFine, ax, Form("mcGen_%s", tag));
  if(isB){   // divide by the MC tag frequency on the gen axis: gen -> all gen b, reco -> reco / f
    TH1D *bFine = matchedPP ? MB->ProjectionY(Form("mcB_%s", tag), 1, MB->GetNbinsX()) : flavPt(G, {-5, 5}, Form("mcB_%s", tag));
    bFine->SetDirectory(nullptr);
    TH1D *bAll = toAxis(bFine, ax, Form("mcBall_%s", tag)); delete bFine;
    for(int k = 1; k <= ax->GetNbinsX(); k++){
      const double t = L.gen->GetBinContent(k), a = bAll->GetBinContent(k), w = t > 0. ? a/t : 0.;
      L.reco->SetBinContent(k, L.reco->GetBinContent(k)*w); L.reco->SetBinError(k, L.reco->GetBinError(k)*w);
    }
    delete L.gen; L.gen = bAll;
  }
  L.reco->Scale(1./norm); L.gen->Scale(1./norm);
  delete R; delete G; delete MB; delete all; delete rFine; delete gFine;
  return L;
}
}

void plotDoubleRatio_noUnfold_PF(TString chainTag = "_csvV2_2D7bins_nIterOpt",
                                 TString fileTag = "_noFlatJEU_fakeGeoOnly_csvV2_2D7bins_nIterOpt_noRecoFloor_normSep_noStitch",
                                 double ptLo = 80., double ptHi = 300., TString q = "bOverIncl", TString outSfx = "", bool withMC = true){   // outSfx (2026-11-19): appended to the figure name; withMC: MC gen / reco overlay (dnu::mcLevels)
  if(q != "bOverIncl" && q != "b" && q != "incl"){ printf("ERROR: q = bOverIncl, b or incl\n"); return; }
  initPlotStyle();
  const TString repo = "/home/clayton/Analysis/code/bJetRaaAnalysis";
  const TString pChain = repo + "/rootFiles/BJetPerZ_PFJets/bJetChain_PFJets_PbPb_dedicatedPurity" + chainTag + ".root";
  const TString pPP    = repo + "/rootFiles/CorrectedBJetSpectra/Data/unfoldedBJetSpectrum_PFJets_pp" + chainTag + ".root";
  const TString pRes   = repo + "/rootFiles/systematics/bJetsPerZSys_PF_MBcaloMatched_JEUppCorr" + fileTag + ".root";
  const TString pResI  = repo + "/rootFiles/systematics/inclJetsPerZSys_PF_MBcaloMatched_JEUppCorr" + fileTag + ".root";
  TFile *fC = TFile::Open(pChain), *fP = TFile::Open(pPP), *fR = TFile::Open(q == "incl" ? pResI : pRes);
  if(!fC || fC->IsZombie() || !fP || fP->IsZombie() || !fR || fR->IsZombie()){ printf("ERROR: inputs\n  %s\n  %s\n  %s\n", pChain.Data(), pPP.Data(), pRes.Data()); return; }
  TNamed *src = (TNamed*) fC->Get("inclusiveSource");
  if(!src){ printf("ERROR: no inclusiveSource in %s\n", pChain.Data()); return; }
  TFile *fI = TFile::Open(src->GetTitle());
  if(!fI || fI->IsZombie()){ printf("ERROR: inclusive file %s\n", src->GetTitle()); return; }
  printf("chain     %s\npp b      %s\ninclusive %s\nresults   %s\n", pChain.Data(), pPP.Data(), src->GetTitle(), (q == "incl" ? pResI : pRes).Data());
  if(!pubZ::enabled()) printf("NOTE: BJET_NZ_SOURCE=own; N_Z cancels in b / incl, so the result does not depend on it\n");

  // reco-level b / incl per system: 0 = pp, c = 1..4 (0-10 ... 50-80%)
  const char *sysTag[5] = {"pp", "C1", "C2", "C3", "C4"};
  TH1D *bi[5], *bR[5], *iR[5];
  for(int s = 0; s < 5; s++){
    TH1D *meas = (TH1D*) (s == 0 ? fP->Get("h_bJetPt_measured") : fC->Get(Form("bJetPt_meas_%s", sysTag[s])));
    TH1D *unf  = (TH1D*) (s == 0 ? fP->Get("h_bJetPt_unfolded") : fC->Get(Form("bJetPt_unf_%s", sysTag[s])));
    TH1D *perZ = (TH1D*) fC->Get(Form("bJetsPerZ_%s", sysTag[s]));
    TH1D *iM   = (TH1D*) fI->Get(Form("h_jeuDataMeas_%s", sysTag[s]));
    if(!meas || !unf || !perZ || !iM){ printf("ERROR: %s histograms missing\n", sysTag[s]); return; }
    if(meas->GetNbinsX() != perZ->GetNbinsX() || unf->GetNbinsX() != perZ->GetNbinsX()){ printf("ERROR: %s b-jet axes differ\n", sysTag[s]); return; }
    const double nz = s == 0 ? pubZ::nzPP() : pubZ::nzSlices(coarseSliceLo[s-1], coarseSliceHi[s-1]);
    TH1D *b = (TH1D*) meas->Clone(Form("bReco_%s", sysTag[s])); b->SetDirectory(nullptr);
    for(int k = 1; k <= b->GetNbinsX(); k++){
      const double u = unf->GetBinContent(k), f = u > 0. ? perZ->GetBinContent(k)/u : 0.;
      b->SetBinContent(k, meas->GetBinContent(k)*f); b->SetBinError(k, meas->GetBinError(k)*f);
    }
    TH1D *in = dnu::toAxis(iM, perZ, Form("iReco_%s", sysTag[s]));
    in->Scale(1./nz, "width");
    bi[s] = (TH1D*) b->Clone(Form("biReco_%s", sysTag[s])); bi[s]->SetDirectory(nullptr);
    bi[s]->Divide(in);   // b and incl independent samples (SingleMuon vs jet PDs): errors in quadrature
    bR[s] = b; iR[s] = in;
  }

  // MC: R at gen and reco level per class (dnu::mcLevels), same axis and quantity as the data
  TH1D *mcGenR[5] = {nullptr}, *mcRecoR[5] = {nullptr};
  if(withMC){
    const TString sd = repo + "/rootFiles/scanningOuput/";
    TFile *iPP = TFile::Open(sd + "PYTHIA/PYTHIA_DiJet_response_pThat-15_mu12_pTmu-15_tight_jetTrkMaxFilter_doPThatCorrelationFilterTight_2026-8-3.root");
    TFile *iAA = TFile::Open(sd + "PYTHIAHYDJET/PYTHIAHYDJET_response_DiJet_manualJEC_caloJetMatched_anaMuTag_pThat-15_mu12_pTmu-15_tight_vzReweight_hiBinReweight_hiBinShift-10_jetTrkMaxFilter_doPThatCorrelationFilterTight_2026-10-6_ultraFineCentBins.root");
    TFile *bPP[2] = {TFile::Open(Form("%s%s", ppRespDirPFJets, ppRespFilesPFJets[0].c_str())), TFile::Open(Form("%s%s", ppRespDirPFJets, ppRespFilesPFJets[1].c_str()))};
    TFile *bAA = TFile::Open(pbpbRespVariant() ? pbpbRespVariant() : phRespPathPFJets);
    if(!iPP || !iAA || !bPP[0] || !bPP[1] || !bAA){ printf("ERROR: MC response files\n"); return; }
    jerSmear::announce("MC responses");
    TH1D *ax = (TH1D*) fC->Get("bJetsPerZ_pp");
    TH1D *mG[5], *mR[5];
    printf("\nMC, %s gen level / reco level per class\n", q.Data());
    for(int s = 0; s < 5; s++){
      dnu::MCLevels lb, li;
      if(q != "incl") lb = s == 0 ? dnu::mcLevels(bPP, 2, ppRespNamePFJets, 0, false, true, ax, "b_pp", true)
                                  : dnu::mcLevels(&bAA, 1, "h_matchedRecoJetPt_genJetPt_bJets", s, false, true, ax, Form("b_C%d", s));
      if(q != "b")    li = s == 0 ? dnu::mcLevels(&iPP, 1, "h_matchedRecoJetPt_genJetPt_allJets", 0, false, false, ax, "i_pp")
                                  : dnu::mcLevels(&iAA, 1, "h_matchedRecoJetPt_genJetPt_allJets", s, true, false, ax, Form("i_C%d", s));
      if((q != "incl" && !lb.gen) || (q != "b" && !li.gen)) return;
      if(q == "b"){ mG[s] = lb.gen; mR[s] = lb.reco; }
      else if(q == "incl"){ mG[s] = li.gen; mR[s] = li.reco; }
      else { mG[s] = lb.gen; mG[s]->Divide(li.gen); mR[s] = lb.reco; mR[s]->Divide(li.reco); }
    }
    for(int s = 1; s < 5; s++){
      mcGenR[s] = (TH1D*) mG[s]->Clone(Form("mcGenR_%d", s)); mcGenR[s]->SetDirectory(nullptr); mcGenR[s]->Divide(mG[0]);
      mcRecoR[s] = (TH1D*) mR[s]->Clone(Form("mcRecoR_%d", s)); mcRecoR[s]->SetDirectory(nullptr); mcRecoR[s]->Divide(mR[0]);
    }
  }

  const int NCOL = 4; const char *colName[NCOL] = {"50-80%", "30-50%", "10-30%", "0-10%"}; const int colC[NCOL] = {4, 3, 2, 1};
  TH1D *hReco[NCOL], *hUnf[NCOL], *hR[NCOL], *ySys[NCOL], *hMG[NCOL] = {nullptr}, *hMR[NCOL] = {nullptr}, *hMRat[NCOL] = {nullptr};
  const char *qName = q == "b" ? "R_Z(b)" : q == "incl" ? "R_Z(incl)" : "R_Z(b) / R_Z(incl)";
  TH1D **num = q == "b" ? bR : q == "incl" ? iR : bi;
  auto key = [&](const char *what, int c){ return q == "incl" ? Form("h_%s_PbPbOverPP_C%d_bjet", what, c) : Form("h_%s_%s_PbPbOverPP_C%d", what, q.Data(), c); };
  printf("\n%s, reco (no unfolding) / unfolded nominal\n", qName);
  for(int i = 0; i < NCOL; i++){
    const int c = colC[i];
    TH1D *r = (TH1D*) num[c]->Clone(Form("hReco%d", c)); r->SetDirectory(nullptr); r->Divide(num[0]);
    TH1D *n = (TH1D*) fR->Get(key("nom", c)), *sn = (TH1D*) fR->Get(key("statRel", c));
    TH1D *yn = (TH1D*) fR->Get(key("sysRel_total", c));
    if(!n || !sn || !yn){ printf("ERROR: results C%d missing\n", c); return; }
    if(n->GetNbinsX() != r->GetNbinsX()){ printf("ERROR: results and chain axes differ (%d vs %d bins)\n", n->GetNbinsX(), r->GetNbinsX()); return; }
    hUnf[i] = (TH1D*) n->Clone(Form("hUnf%d", c)); hUnf[i]->SetDirectory(nullptr); ySys[i] = yn;
    hReco[i] = r; hR[i] = (TH1D*) r->Clone(Form("hR%d", c)); hR[i]->SetDirectory(nullptr);
    printf("%-7s", colName[i]);
    for(int b = 1; b <= r->GetNbinsX(); b++){
      const double lo = r->GetBinLowEdge(b), hi = r->GetXaxis()->GetBinUpEdge(b);
      const bool in = lo > ptLo - 1e-6 && hi < ptHi + 1e-6 && n->GetBinContent(b) > 0. && r->GetBinContent(b) > 0.;
      if(!in){ for(TH1D *h : {hReco[i], hUnf[i], hR[i]}){ h->SetBinContent(b, -9.); h->SetBinError(b, 0.); } continue; }
      hUnf[i]->SetBinError(b, n->GetBinContent(b)*sn->GetBinContent(b));
      hR[i]->SetBinContent(b, r->GetBinContent(b)/n->GetBinContent(b)); hR[i]->SetBinError(b, r->GetBinError(b)/n->GetBinContent(b));
      printf("  %3.0f-%3.0f %.2f +- %.2f / %.2f (x%.2f)", lo, hi, r->GetBinContent(b), r->GetBinError(b), n->GetBinContent(b), hR[i]->GetBinContent(b));
    }
    printf("\n");
    if(withMC){   // MC on the same reported bins
      hMG[i] = mcGenR[c]; hMR[i] = mcRecoR[c];
      hMRat[i] = (TH1D*) hMR[i]->Clone(Form("hMRat%d", c)); hMRat[i]->SetDirectory(nullptr); hMRat[i]->Divide(hMG[i]);
      printf("  MC  ");
      for(int b = 1; b <= hMG[i]->GetNbinsX(); b++){
        const double lo = hMG[i]->GetBinLowEdge(b), hi = hMG[i]->GetXaxis()->GetBinUpEdge(b);
        if(!(lo > ptLo - 1e-6 && hi < ptHi + 1e-6) || hMG[i]->GetBinContent(b) <= 0.){
          for(TH1D *h : {hMG[i], hMR[i], hMRat[i]}){ h->SetBinContent(b, -9.); h->SetBinError(b, 0.); } continue; }
        printf("  %3.0f-%3.0f gen %.2f reco %.2f (x%.2f +- %.2f)", lo, hi, hMG[i]->GetBinContent(b), hMR[i]->GetBinContent(b), hMRat[i]->GetBinContent(b), hMRat[i]->GetBinError(b));
      }
      printf("\n");
    }
  }

  const double yLo = 0., yHi = q == "bOverIncl" ? 2.8 : withMC ? (q == "incl" ? 4.0 : 2.2) : 1.4, rLo = q == "incl" ? 0.5 : q == "b" ? 0.5 : 0.3, rHi = q == "incl" ? 4.2 : q == "b" ? 2.1 : 1.7;
  TCanvas *cv = new TCanvas("cvDRnoUnf" + q, "", 2000, 1000);
  GridPads g = makeGridPads(cv, NCOL, 2, 0.06, 0.01, 0.12, 0.075);
  const double split = g.bm + 0.33*(1. - g.bm - g.tm);
  for(int i = 0; i < NCOL; i++){
    TPad *t = g.at(i, 0), *b = g.at(i, 1); double x1, y1, x2, y2;
    t->GetPadPar(x1, y1, x2, y2); t->SetPad(x1, split, x2, y2); t->SetTopMargin(g.tm/(1. - split));
    b->GetPadPar(x1, y1, x2, y2); b->SetPad(x1, 0., x2, split); b->SetBottomMargin(g.bm/split);
  }
  const double fs = 0.055;
  for(int i = 0; i < NCOL; i++){
    g.at(i, 0)->cd();
    TH1F *fr = gPad->DrawFrame(ptLo, yLo, ptHi, yHi); g.styleFrame(fr, i, 0, fs);
    fr->GetYaxis()->SetLabelFont(43); fr->GetYaxis()->SetLabelSize(i == 0 ? 34 : 0); fr->GetYaxis()->ChangeLabel(1, -1, 0.);
    fr->GetXaxis()->SetNdivisions(505);
    TLine *one = new TLine(ptLo, 1., ptHi, 1.); one->SetLineStyle(2); one->SetLineColor(kGray + 2); one->SetLineWidth(2); one->Draw();
    for(int b = 1; b <= hUnf[i]->GetNbinsX(); b++){
      const double y = hUnf[i]->GetBinContent(b); if(y <= 0.) continue;
      const double e = y*ySys[i]->GetBinContent(b);
      TBox *bx = new TBox(hUnf[i]->GetBinLowEdge(b), y - e, hUnf[i]->GetXaxis()->GetBinUpEdge(b), y + e);
      bx->SetFillColorAlpha(kGray + 1, 0.45); bx->SetLineWidth(0); bx->Draw();
    }
    if(withMC){
      styleH(hMG[i], okabeHex[6], markOpenDiamond, 3.2); hMG[i]->SetLineWidth(3); hMG[i]->Draw("E1 X0 SAME");
      styleH(hMR[i], okabeHex[6], markFilledDiamond, 3.2); hMR[i]->SetLineWidth(3); hMR[i]->Draw("E1 X0 SAME");
    }
    if(withMC) for(int b = 1; b <= hMR[i]->GetNbinsX(); b++){ const double r = hMR[i]->GetBinContent(b);
      if(r > yHi) printf("NOTE: %s %.0f-%.0f GeV MC reco level %.2f off scale (not drawn)\n", colName[i], hMR[i]->GetBinLowEdge(b), hMR[i]->GetXaxis()->GetBinUpEdge(b), r); }
    styleH(hReco[i], okabeHex[5], markFilledSquare, 2.4); hReco[i]->SetLineWidth(3); hReco[i]->Draw("E1 X0 SAME");
    styleH(hUnf[i], hexData, markOpenCircle, 3.0); hUnf[i]->SetLineWidth(3); hUnf[i]->Draw("E1 X0 SAME");
    gPad->RedrawAxis();
    g.text(i, 0, 0.10, colName[i], 0.065, 62);
    if(i == 0){
      const double fL = gPad->GetLeftMargin(), fW = 1. - fL - gPad->GetRightMargin();
      const double fB = gPad->GetBottomMargin(), fH = 1. - fB - gPad->GetTopMargin();
      TLegend *lg = withMC ? new TLegend(fL + 0.30*fW, fB + 0.60*fH, fL + fW, fB + 0.97*fH)   // upper part: data and MC sit below ~0.55 of the frame
                           : new TLegend(fL + 0.04*fW, 0.04, fL + fW, 0.22);
      lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextFont(43); lg->SetTextSize(30);
      lg->AddEntry(hUnf[i], "unfolded (syst.)", "pe"); lg->AddEntry(hReco[i], "not unfolded", "pe");
      if(withMC){ lg->AddEntry(hMG[i], "MC gen level", "pe"); lg->AddEntry(hMR[i], "MC reco level", "pe"); }
      lg->Draw();
    }
    g.at(i, 1)->cd();
    TH1F *fb = gPad->DrawFrame(ptLo, rLo, ptHi, rHi); g.styleFrame(fb, i, 1, fs);
    fb->GetXaxis()->SetLabelFont(43); fb->GetXaxis()->SetLabelSize(34); fb->GetXaxis()->SetNdivisions(505);
    fb->GetYaxis()->SetLabelFont(43); fb->GetYaxis()->SetLabelSize(i == 0 ? 34 : 0);
    fb->GetYaxis()->SetNdivisions(504); fb->GetXaxis()->SetTickLength(0.03*0.67/0.33);
    TLine *u = new TLine(ptLo, 1., ptHi, 1.); u->SetLineStyle(2); u->SetLineColor(kGray + 2); u->SetLineWidth(2); u->Draw();
    if(withMC){ styleH(hMRat[i], okabeHex[6], markFilledDiamond, 3.2); hMRat[i]->SetLineWidth(3); hMRat[i]->Draw("E1 X0 SAME"); }
    styleH(hR[i], okabeHex[5], markFilledSquare, 2.4); hR[i]->SetLineWidth(3); hR[i]->Draw("E1 X0 SAME");
    for(int b = 1; b <= hR[i]->GetNbinsX(); b++){ const double r = hR[i]->GetBinContent(b);
      if(r > 0. && (r < rLo || r > rHi)) printf("NOTE: %s %.0f-%.0f GeV ratio %.2f off scale (not drawn)\n", colName[i], hR[i]->GetBinLowEdge(b), hR[i]->GetXaxis()->GetBinUpEdge(b), r); }
    gPad->RedrawAxis();
  }
  cv->cd();
  { TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.040); t.SetTextAlign(21);
    t.DrawLatex(g.lm + (1. - g.lm - g.rm)/2., 0.018, "#it{p}_{T}^{jet} (GeV)");
    t.SetTextAngle(90);
    t.DrawLatex(0.018, split + 0.5*(1. - g.tm - split), q == "b" ? "#it{b}-jet #it{R}_{Z}" : q == "incl" ? "inclusive-jet #it{R}_{Z}" : "#it{R}_{Z}(#it{b}) / #it{R}_{Z}(incl.)");
    t.SetTextSize(0.030); t.DrawLatex(0.018, g.bm + 0.5*(split - g.bm), withMC ? "reco / unf. (gen)" : "not unf. / unf."); }
  g.cmsLabel(cv, "Internal", "PbPb / pp (5.02 TeV)", 1.0);
  const TString out = repo + "/figures/fullChain_PF_MBcaloMatched/14_fileTag/" + (q == "b" ? "bJetRZ" : q == "incl" ? "inclRZ" : "doubleRatio") + "_noUnfold" + chainTag + outSfx + ".pdf";
  savePdfTight(cv, out);
}
