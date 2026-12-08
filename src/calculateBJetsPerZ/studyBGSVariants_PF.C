// Study (2026-10-07): the gluon-splitting (bGS) treatment of the b-purity fit in
// the plain-PF chain, and what it does to b jets per Z, the b-jet fraction and
// (b / inclusive) PbPb / pp.
//
// WHY. At 150-200 GeV the central (b/incl) PbPb/pp comes out 0.56 (0-10%) and
// 0.71 (10-30%); in 10-30% most of it is the purity (0.71 of pp). The nominal
// fit raises the bGS share of the b template by +0.175 ABSOLUTE above PYTHIA's
// natural share in every system, but a free 3-template fit prefers 0.13-0.14 in
// 0-10/10-30% (natural 0.24-0.28) while pp prefers the natural share (0.31 vs
// 0.28) -- see memory "central b-purity ptRel degeneracy".
//
// VARIANTS, the same treatment on BOTH sides of every ratio:
//   nominal  2 templates, bGS share natural + 0.175 (h_bPurity_2tpl_GSplus0p175)
//   natGS    2 templates, natural bGS share          (h_bPurity_2tpl_naturalGS)
//   freeGS   3 templates, bGS share free            (h_bPurity_3tpl_freeGS)
// from plotBPurity_caloJets_pp.C / plotBPurity_caloJets_PbPb.C ("PFJets").
//
// The chain downstream of the purity is rebuilt here, unchanged: purity x
// muon-tagged counts (PbPb buffer bins below 80 GeV take the 80-100 purity, as
// bJetChain_caloJets_PbPb.C), Bayes unfolding with the plain-PF muon-tagged
// responses (floor 50; N pp 3, PbPb 4/4/3/3), / f (pp: f_pp; PbPb: f_pp x
// muEff/0.9708), pp / the data/MC muon scale factor, / N_Z; the inclusive per Z
// is the chain's. The nominal variant is checked against the chain outputs first.
//
// Output  figures/fullChain_PF_MBcaloMatched/10_bGSStudy/bGSVariants_{bFraction,bOverInclPbPbOverPP,bPbPbOverPP}.pdf
//         rootFiles/BJetPerZ_PFJets/bGSVariants_PF.root
//
// Usage, from src/calculateBJetsPerZ/:
//   root -l -b -q -e 'gSystem->Load("/home/clayton/Programs/RooUnfold/build/libRooUnfold.so"); gInterpreter->AddIncludePath("/home/clayton/Programs/RooUnfold/build");' studyBGSVariants_PF.C
#if !(defined(__CINT__) || defined(__CLING__)) || defined(__ACLIC__)
#include "RooUnfoldResponse.h"
#include "RooUnfoldBayes.h"
#endif
#include "../../headers/plotting/plotStyle.h"
#include "../../headers/functions/divideByBinwidth.h"
#include "../../headers/functions/dataDrivenPrior.h"
#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TCanvas.h"
#include "TLatex.h"
#include "TLine.h"
#include "TSystem.h"

namespace bgsv {
const char *base = "/home/clayton/Analysis/code/bJetRaaAnalysis";
const char *respPP = "/home/clayton/Analysis/code/bJetMuonTaggingAnalysis/rootFiles/scanningOutput/PYTHIA/latest/response/PYTHIA_DiJet_response_pThat-15_mu12_pTmu-15_tight_vzReweight_jetTrkMaxFilter_removeHYDJETjet0p35CutOnGen_2026-2-18_muTaggedJetsNoTrigger.root";
const char *respAA = "/home/clayton/Analysis/code/bJetMuonTaggingAnalysis/rootFiles/scanningOutput/PYTHIAHYDJET/latest/response/PYTHIAHYDJET_response_DiJet_pThat-15_mu12_pTmu-15_tight_vzReweight_hiBinReweight_hiBinShift-10_leadingXjetDumpFilter_jetTrkMaxFilter_removeHYDJETjet0p35CutOnGen_weightCut_2026-2-18_muTaggedJetsNoTrigger.root";
const int NE = 10; const double E[NE] = {50,60,70,80,100,120,150,200,300,500}; const int NB = NE - 1;
const double floorPt = 50., ppMuSF = 0.9663/0.9708, effMuPP = 0.9708;
const int nIt[5] = {3, 4, 4, 3, 3};
const double muEff[5] = {0.9708, 0.8627, 0.9069, 0.9856, 0.9778};
const char *cls[5] = {"pp", "C1", "C2", "C3", "C4"};
const char *clsLabel[5] = {"pp", "0-10%", "10-30%", "30-50%", "50-80%"};
const int NV = 3;
// variant 0 must be the chain's nominal: since 2026-10-07 the PF nominal has no
// bGS boost (bGSShiftNominal() = 0), and the unfolding uses the data-driven prior
const char *vName[NV]  = {"2tpl_naturalGS", "2tpl_GSplus0p175", "3tpl_freeGS"};
const char *vLabel[NV] = {"nominal: natural bGS share", "bGS share + 0.175", "bGS share free (3 templates)"};

TH2D* rb2(TH2 *h, const char *n){
  TH2D *o = new TH2D(n, "", NB, E, NB, E); o->SetDirectory(nullptr); o->Sumw2();
  for(int i = 1; i <= h->GetNbinsX(); i++) for(int j = 1; j <= h->GetNbinsY(); j++){
    int a = o->GetXaxis()->FindBin(h->GetXaxis()->GetBinCenter(i)), b = o->GetYaxis()->FindBin(h->GetYaxis()->GetBinCenter(j));
    if(a < 1 || a > NB || b < 1 || b > NB) continue;
    o->SetBinContent(a, b, o->GetBinContent(a, b) + h->GetBinContent(i, j));
    o->SetBinError(a, b, std::hypot(o->GetBinError(a, b), h->GetBinError(i, j)));
  }
  return o;
}
// unfolded counts, floor on the reco side, truth from the untruncated matrix
TH1D* unfold(TH2D *R, TH1D *meas, int N, const char *name){
  TH1D *truth = R->ProjectionY(Form("%s_t", name), 1, NB);
  TH2D *Rt = (TH2D*) R->Clone(Form("%s_R", name));
  for(int i = 1; i <= NB; i++) if(E[i] <= floorPt + 1e-6) for(int j = 0; j <= NB+1; j++){ Rt->SetBinContent(i, j, 0.); Rt->SetBinError(i, j, 0.); }
  TH1D *mm = Rt->ProjectionX(Form("%s_m", name), 1, NB);
  TH1D *in = (TH1D*) meas->Clone(Form("%s_in", name));
  for(int i = 1; i <= NB; i++) if(E[i] <= floorPt + 1e-6){ in->SetBinContent(i, 0.); in->SetBinError(i, 0.); }
  RooUnfoldResponse r(mm, truth, Rt);
  RooUnfoldBayes u(&r, in, N); u.SetVerbose(0);
  TH1D *U = (TH1D*) u.Hunfold()->Clone(name); U->SetDirectory(nullptr);
  return U;
}
} // namespace bgsv
using namespace bgsv;

void studyBGSVariants_PF()
{
  initPlotStyle();
  TFile *fC  = TFile::Open(Form("%s/rootFiles/BJetPerZ_PFJets/bJetChain_PFJets_PbPb_dedicatedPurity.root", base));
  TFile *fPu = TFile::Open(Form("%s/rootFiles/bPurityResults/bPurity_PFJets_pp.root", base));
  TFile *fAu = TFile::Open(Form("%s/rootFiles/bPurityResults/bPurity_PFJets_PbPb.root", base));
  TFile *fPs = TFile::Open(Form("%s/rootFiles/MuTagMuTrigBJetSpectra/Data/bJetSpectrum_PFJets_pp.root", base));
  TFile *fPf = TFile::Open(Form("%s/rootFiles/CorrectedBJetSpectra/Data/bJetSpectrum_inclusive_PFJets_pp.root", base));
  TFile *fRp = TFile::Open(respPP), *fRa = TFile::Open(respAA);
  for(TFile *f : {fC, fPu, fAu, fPs, fPf, fRp, fRa}) if(!f || f->IsZombie()){ printf("ERROR: an input did not open\n"); return; }
  TVectorD *NZ = nullptr;
  { TFile *fI = TFile::Open(Form("%s/src/calculateJetsPerZ/rootFiles/JetsPerZ/jetsPerZSpectra_PFJets_MBcaloMatched_coarseMuEff_unfold1iter.root", base)); NZ = (TVectorD*) fI->Get("NZ"); }
  if(!NZ){ printf("ERROR: N_Z missing\n"); return; }
  TH1D *fpp = (TH1D*) fPf->Get("h_muTagFrequency");

  TH1D *bPerZ[NV][5], *frac[NV][5], *dr[NV][5], *rb[NV][5];
  for(int v = 0; v < NV; v++) for(int s = 0; s < 5; s++){
    // tagged counts and purity on the chain axis
    TH1D *tag = s == 0 ? (TH1D*) fPs->Get("h_muTagJetPt_counts") : (TH1D*) fC->Get(Form("muTagJetPt_%s", cls[s]));
    TH1D *pur = s == 0 ? (TH1D*) fPu->Get(Form("h_bPurity_%s", vName[v])) : (TH1D*) fAu->Get(Form("h_bPurity_%s_%s", vName[v], cls[s]));
    if(!tag || !pur){ printf("ERROR: input missing for %s %s\n", vName[v], cls[s]); return; }
    TH1D *meas = (TH1D*) tag->Clone(Form("meas_%d_%d", v, s)); meas->SetDirectory(nullptr);
    for(int b = 1; b <= NB; b++){
      double p = pur->GetBinContent(b);
      if(s > 0 && E[b-1] < 80. - 1e-6) p = pur->GetBinContent(pur->FindBin(81.));   // PbPb buffer bins: the 80-100 purity
      if(s > 0 && E[b-1] >= 80. - 1e-6 && ((TH1D*)fC->Get(Form("bPurity_%s", cls[s])))->GetBinContent(b) <= 0.) p = 0.;   // windows without a fit
      meas->SetBinContent(b, tag->GetBinContent(b)*p); meas->SetBinError(b, tag->GetBinError(b)*p);
    }
    TH2D *R = rb2((TH2*) (s == 0 ? fRp->Get("h_matchedRecoJetPt_genJetPt_bJets") : fRa->Get(Form("h_matchedRecoJetPt_genJetPt_bJets_C%d", s))), Form("R_%d_%d", v, s));
    // data-driven prior, as the chain (dataDrivenPrior.h): fit the tilt on the
    // FINE matrix, then unfold with the tilted one
    TH2 *fine0 = (TH2*) (s == 0 ? fRp->Get("h_matchedRecoJetPt_genJetPt_bJets") : fRa->Get(Form("h_matchedRecoJetPt_genJetPt_bJets_C%d", s)));
    TH2D *fine = (TH2D*) fine0->Clone(Form("fine_%d_%d", v, s)); fine->SetDirectory(nullptr);
    double kT = fitPriorTilt(fine, [&](TH2D *f, TH1D *&t){ TH2D *r = rb2(f, "pfR"); t = r->ProjectionY("pfT", 1, NB); t->SetDirectory(nullptr); TH1D *u = unfold(r, meas, nIt[s], "pfU"); delete r; return u; }, 80., 300.);
    TH2D *tilted = tiltGenRows(fine, kT, Form("tilt_%d_%d", v, s)); delete R; R = rb2(tilted, Form("Rt_%d_%d", v, s));
    TH1D *U = unfold(R, meas, nIt[s], Form("U_%d_%d", v, s));
    TH1D *b = (TH1D*) U->Clone(Form("bPerZ_%s_%s", vName[v], cls[s])); b->SetDirectory(nullptr);
    for(int i = 1; i <= NB; i++){
      double f = fpp->GetBinContent(i)*(s == 0 ? 1. : muEff[s]/effMuPP)*(s == 0 ? ppMuSF : 1.);
      b->SetBinContent(i, f > 0. ? b->GetBinContent(i)/f : 0.); b->SetBinError(i, f > 0. ? b->GetBinError(i)/f : 0.);
      if(s > 0 && ((TH1D*)fC->Get(Form("bPurity_%s", cls[s])))->GetBinContent(i) <= 0.){ b->SetBinContent(i, 0.); b->SetBinError(i, 0.); }
    }
    b->Scale(1./(*NZ)[s]); divideByBinwidth(b);
    bPerZ[v][s] = b;
    TH1D *inc = (TH1D*) fC->Get(Form("jetsPerZ_%s", cls[s]));
    frac[v][s] = (TH1D*) b->Clone(Form("bFrac_%s_%s", vName[v], cls[s])); frac[v][s]->SetDirectory(nullptr); frac[v][s]->Divide(inc);
  }
  // reproduction check, nominal vs the chain
  double mx = 0.;
  for(int s = 0; s < 5; s++){ TH1D *c = (TH1D*) fC->Get(Form("bJetsPerZ_%s", cls[s]));
    for(int i = 4; i <= NB; i++) if(c->GetBinContent(i) > 0.) mx = TMath::Max(mx, fabs(bPerZ[0][s]->GetBinContent(i)/c->GetBinContent(i) - 1.)); }
  printf("nominal rebuilt vs the chain's bJetsPerZ, 80-500 GeV: max |rel. diff| %.2e\n", mx);
  for(int v = 0; v < NV; v++) for(int s = 1; s < 5; s++){
    dr[v][s] = (TH1D*) frac[v][s]->Clone(Form("dr_%s_%s", vName[v], cls[s])); dr[v][s]->SetDirectory(nullptr); dr[v][s]->Divide(frac[v][0]);
    rb[v][s] = (TH1D*) bPerZ[v][s]->Clone(Form("rb_%s_%s", vName[v], cls[s])); rb[v][s]->SetDirectory(nullptr); rb[v][s]->Divide(bPerZ[v][0]);
  }

  printf("\n%-8s %-9s", "class", "pT");
  for(int v = 0; v < NV; v++) printf("  %-24s", vName[v]);
  printf("   (b fraction | (b/incl) PbPb/pp)\n");
  for(int s = 0; s < 5; s++) for(int i = 4; i <= 8; i++){
    printf("%-8s %3.0f-%-4.0f", clsLabel[s], E[i-1], E[i]);
    for(int v = 0; v < NV; v++) printf("  %.4f | %-14s", frac[v][s]->GetBinContent(i), s ? Form("%.3f", dr[v][s]->GetBinContent(i)) : "--");
    printf("\n");
  }

  // figures
  TString figDir = Form("%s/figures/fullChain_PF_MBcaloMatched/10_bGSStudy", base);
  gSystem->mkdir(figDir, true);
  const char *hex[NV] = {"#000000", "#E69F00", "#0072B2"};
  const int mk[NV] = {markFilledCircle, markFilledSquare, markFilledDiamond};
  auto panels = [&](TH1D *(*h)[5], int s0, double ylo, double yhi, const char *ytitle, bool unity, const char *file){
    int n = 5 - s0, nx = n == 5 ? 3 : 2, ny = 2;
    TCanvas *cv = new TCanvas(file, "", 520*nx, 460*ny); cv->Divide(nx, ny, 0.001, 0.001);
    for(int p = 0; p < n; p++){
      int s = s0 + p; cv->cd(p + 1);
      gPad->SetLeftMargin(0.15); gPad->SetRightMargin(0.03); gPad->SetTopMargin(0.08); gPad->SetBottomMargin(0.13);
      TH1F *fr = gPad->DrawFrame(80., ylo, 300., yhi);
      fr->GetXaxis()->SetTitle("#it{p}_{T}^{jet} [GeV]"); fr->GetYaxis()->SetTitle(ytitle);
      fr->GetXaxis()->SetTitleSize(0.05); fr->GetYaxis()->SetTitleSize(0.05); fr->GetXaxis()->SetLabelSize(0.045); fr->GetYaxis()->SetLabelSize(0.045);
      if(unity){ TLine *l = new TLine(80., 1., 300., 1.); l->SetLineStyle(7); l->SetLineColor(kGray+2); l->Draw(); }
      TLegend *lg = (p == 0) ? makeLegend(0.18, 0.70, 0.75, 0.90, 0.042) : nullptr;
      for(int v = 0; v < NV; v++){
        TH1D *d = (TH1D*) h[v][s]->Clone(Form("d_%s_%d_%d", file, v, s)); d->SetDirectory(nullptr);
        for(int i = 1; i <= NB; i++) if(E[i-1] < 80. - 1e-6 || d->GetBinContent(i) <= 0.){ d->SetBinContent(i, -999.); d->SetBinError(i, 0.); }
        styleH(d, hex[v], mk[v], 1.1); d->Draw("E1 X0 same");
        if(lg) lg->AddEntry(d, vLabel[v], "pe");
      }
      if(lg) lg->Draw();
      TLatex la; la.SetNDC(); la.SetTextFont(42); la.SetTextSize(0.05);
      la.DrawLatex(0.18, 0.935, Form("%s, PF jets, stat. only", s == 0 ? "pp" : Form("PbPb %s", clsLabel[s])));
    }
    savePdfTight(cv, Form("%s/%s.pdf", figDir.Data(), file)); delete cv;
  };
  panels(frac, 0, 0., 0.12, "#it{b}-jet fraction", false, "bGSVariants_bFraction");
  panels(dr, 1, 0., 2.2, "#it{b} / inclusive: PbPb / pp", true, "bGSVariants_bOverInclPbPbOverPP");
  panels(rb, 1, 0., 1.4, "#it{b} jets per #it{N}_{Z}: PbPb / pp", true, "bGSVariants_bPbPbOverPP");

  TFile *fo = TFile::Open(Form("%s/rootFiles/BJetPerZ_PFJets/bGSVariants_PF.root", base), "recreate");
  for(int v = 0; v < NV; v++) for(int s = 0; s < 5; s++){ bPerZ[v][s]->Write(); frac[v][s]->Write(); if(s){ dr[v][s]->Write(); rb[v][s]->Write(); } }
  fo->Close();
  printf("\nfigures in %s\n", figDir.Data());
}
