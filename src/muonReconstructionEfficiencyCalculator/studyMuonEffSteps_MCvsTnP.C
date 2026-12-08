// Muon efficiency uncertainty, items 1 and 2 of the 2026-10-21 plan (user):
//
// 1. the SIMULATION statistical error done right. The analysis muEffErr
//    (0.0103 pp, 0.0264 / 0.0205 / 0.0114 / 0.0127) is sqrt(eps(1-eps)/sum w), with the
//    sum of event weights taken as a count; it depends on the weight normalization and
//    has no statistical meaning. Here: Clopper-Pearson on the effective count
//    N_eff = (sum w)^2 / sum w^2.
//
// 2. the simulation efficiency split into the two steps the scan records, and the
//    identification step compared with the data tag and probe:
//      object   gen muon -> any reco muon object within dR < 0.03   (gen pT > 15)
//      ID       matched muon object -> analysis tight ID            (reco pT > 15)
//    tight | gen (in use) ~ object x ID. The data "all" step (any muon object -> tight,
//    Z probes, pT > 15, |eta| < 2.0, same-sign subtraction) is the same definition as
//    the ID step, so SF_ID = data / simulation is a data/simulation scale factor for
//    it. The object step has no data counterpart; the data "trk" step (STA -> inner
//    track) is shown as the part of it that is measured, and is ~1 everywhere.
//
// Not like-for-like: the simulation muons are all gen muons of the dijet samples
// (mostly heavy-flavor decays inside jets), the data probes are isolated Z muons.
// The PbPb tag-and-probe sample is muon triggered (biased up by <= 0.002-0.004,
// t = 0.9 lower bound of muonTagAndProbeEfficiency.C).
//
// Inputs: the muonReco scans of plotMuonRecoEff_MC_vsCent.C (sibling repo, read only);
//   data tag-and-probe values from muonTagAndProbeEfficiency.C (2026-10-21 run, same
//   inputs as headers/fitParameters/muonRecoEff_tagAndProbe.h), copied below.
// Output: figures/muonReconstructionEfficiency/muonEffSteps_MCvsTnP.pdf
// Usage: root -l -b -q studyMuonEffSteps_MCvsTnP.C   (from this directory)
#include "TFile.h"
#include "TH1D.h"
#include "TEfficiency.h"
#include "TGraphAsymmErrors.h"
#include "TCanvas.h"
#include "TLatex.h"
#include "TLine.h"
#include "TBox.h"
#include "TLegend.h"
#include <cmath>
#include <cstdio>
#include <functional>
#include "../../headers/plotting/plotStyle.h"
#include "../../headers/plotting/gridPads.h"

namespace mes {
const char *fPbPb = "/home/clayton/Analysis/code/bJetMuonTaggingAnalysis/rootFiles/scanningOutput/PYTHIAHYDJET/final/PYTHIAHYDJET_DiJet_scan_muonReco_mu12_tight.root";
const char *fPP   = "/home/clayton/Analysis/code/bJetMuonTaggingAnalysis/rootFiles/scanningOutput/PYTHIA/final/PYTHIA_scan_muonReco_mu12_tight.root";
const double muPtMin = 15.;
// order: pp, 50-80, 30-50, 10-30, 0-10 (peripheral to central)
const int N = 5;
const char *lab[N]   = {"pp", "50-80%", "30-50%", "10-30%", "0-10%"};
const int   cls[N]   = {0, 4, 3, 2, 1};                    // scan class index, 0 = pp file
const double inUse[N]    = {0.9708, 0.9778, 0.9856, 0.9069, 0.8627};
const double inUseErr[N] = {0.0103, 0.0127, 0.0114, 0.0205, 0.0264};
// data tag and probe, integrated, muonTagAndProbeEfficiency.C 2026-10-21
const double tnpAll[N]     = {0.9638, 0.9776, 0.9709, 0.9673, 0.9573};
const double tnpAllStat[N] = {0.0011, 0.0050, 0.0027, 0.0018, 0.0027};   // larger side
const double tnpAllSyst[N] = {0.0011, 0.0025, 0.0046, 0.0044, 0.0151};
const double tnpTrk[N]     = {0.9998, 0.9993, 1.0000, 0.9993, 1.0000};

struct Eff { double e, lo, hi, nEff; };
Eff effRatio(TFile *f, const char *num, const char *den){
  Eff r{0., 0., 0., 0.};
  TH1D *n = (TH1D*) f->Get(num), *d = (TH1D*) f->Get(den);
  if(!n || !d){ printf("missing %s or %s\n", num, den); return r; }
  const int i1 = d->FindBin(muPtMin + 1e-6), i2 = d->GetNbinsX() + 1;   // overflow included
  double eN, eD;
  const double K = n->IntegralAndError(i1, i2, eN), D = d->IntegralAndError(i1, i2, eD);
  if(D <= 0. || eD <= 0.) return r;
  r.e = K/D;
  const double s = D/(eD*eD);                 // weight -> effective-count scale
  r.nEff = D*s;
  const double k = std::min(K*s, r.nEff);
  r.lo = r.e - TEfficiency::ClopperPearson(r.nEff, k, 0.682689, false);
  r.hi = TEfficiency::ClopperPearson(r.nEff, k, 0.682689, true) - r.e;
  return r;
}
} // namespace mes

void studyMuonEffSteps_MCvsTnP(){
  using namespace mes;
  TFile *fA = TFile::Open(fPbPb), *fB = TFile::Open(fPP);
  if(!fA || fA->IsZombie() || !fB || fB->IsZombie()){ printf("cannot open inputs\n"); return; }

  Eff tot[N], obj[N], idS[N];
  double sf[N], sfErr[N];
  for(int i = 0; i < N; i++){
    TFile *f = cls[i] == 0 ? fB : fA;
    TString c = cls[i] == 0 ? "" : Form("_C%d", cls[i]);
    tot[i] = effRatio(f, "h_tightRecoMuonPt" + c,   "h_inclGenMuonPt" + c);
    obj[i] = effRatio(f, "h_matchedGenMuonPt" + c,  "h_inclGenMuonPt" + c);
    idS[i] = effRatio(f, "h_tightRecoMuonPt" + c,   "h_matchedRecoMuonPt" + c);
    sf[i]  = tnpAll[i]/idS[i].e;
    const double rD = hypot(tnpAllStat[i], tnpAllSyst[i])/tnpAll[i], rM = 0.5*(idS[i].lo + idS[i].hi)/idS[i].e;
    sfErr[i] = sf[i]*hypot(rD, rM);
  }

  printf("\n  muon reco + tight ID efficiency, pT > %.0f GeV, |eta| < 2.0\n", muPtMin);
  printf("  1. simulation statistics (Clopper-Pearson on N_eff) vs the muEffErr in use\n");
  printf("    %-7s  %7s %7s | %7s  -err    +err   N_eff | in-use err  2*err/eps: in use -> N_eff\n", "class", "in use", "recomp.", "tight|gen");
  for(int i = 0; i < N; i++){
    const double eSym = 0.5*(tot[i].lo + tot[i].hi);
    printf("    %-7s  %.4f  %.4f | %.4f  %.4f  %.4f  %5.0f | %.4f       %5.2f%% -> %5.2f%%\n", lab[i], inUse[i], tot[i].e, tot[i].e,
           tot[i].lo, tot[i].hi, tot[i].nEff, inUseErr[i], 200.*inUseErr[i]/inUse[i], 200.*eSym/inUse[i]);
  }
  printf("\n  2. steps: simulation object and ID steps vs data tag and probe\n");
  printf("    %-7s  %-17s %-17s %8s | %-25s %-8s | SF_ID = data/sim     |SF-1|\n", "class", "sim object", "sim ID", "obj x ID", "data all (stat, syst)", "data trk");
  for(int i = 0; i < N; i++)
    printf("    %-7s  %.4f +- %.4f   %.4f +- %.4f   %.4f   | %.4f +- %.4f +- %.4f   %.4f   | %.4f +- %.4f   %5.2f%%\n", lab[i],
           obj[i].e, 0.5*(obj[i].lo + obj[i].hi), idS[i].e, 0.5*(idS[i].lo + idS[i].hi), obj[i].e*idS[i].e,
           tnpAll[i], tnpAllStat[i], tnpAllSyst[i], tnpTrk[i], sf[i], sfErr[i], 100.*fabs(sf[i] - 1.));

  // ---- figure: efficiencies (top), SF_ID (bottom) -------------------------------
  initPlotStyle();
  TCanvas *cv = new TCanvas("cMES", "", 900, 900);
  GridPads g = makeGridPads(cv, 1, 2, 0.13, 0.03, 0.10, 0.06);
  // top pad taller: re-place the two pads by hand (60 / 40)
  const double split = 0.10 + 0.84*0.38;
  g.at(0, 0)->SetPad(0., split, 1., 1.); g.at(0, 0)->SetTopMargin(0.06/(1. - split)); g.at(0, 0)->SetBottomMargin(0.);
  g.at(0, 1)->SetPad(0., 0., 1., split); g.at(0, 1)->SetBottomMargin(0.10/split); g.at(0, 1)->SetTopMargin(0.);
  const int cObj = TColor::GetColor(okabeHex[1]), cId = TColor::GetColor(okabeHex[5]), cTot = TColor::GetColor(hexData), cDat = TColor::GetColor(okabeHex[6]);

  g.at(0, 0)->cd();
  TH1F *fr = gPad->DrawFrame(0., 0.805, N, 1.04);
  fr->GetXaxis()->SetLabelSize(0.); fr->GetXaxis()->SetNdivisions(N, false);
  fr->GetYaxis()->SetLabelSize(0.050); fr->GetYaxis()->SetNdivisions(505);
  fr->GetYaxis()->SetTitle("efficiency"); fr->GetYaxis()->SetTitleSize(0.055); fr->GetYaxis()->SetTitleOffset(1.10);
  fr->GetXaxis()->SetTickLength(0.015); fr->GetYaxis()->SetTickLength(0.012);
  TLine *one = new TLine(0., 1., N, 1.); one->SetLineStyle(7); one->SetLineColor(kGray+2); one->Draw();
  TLine *sep = new TLine(1., 0.805, 1., 1.04); sep->SetLineStyle(3); sep->SetLineColor(kGray+2); sep->Draw();
  auto graph = [&](int col, int mk, double dx, std::function<void(int, double&, double&, double&)> v){
    TGraphAsymmErrors *gr = new TGraphAsymmErrors(N);
    for(int i = 0; i < N; i++){ double y, lo, hi; v(i, y, lo, hi); gr->SetPoint(i, i + 0.5 + dx, y); gr->SetPointError(i, 0., 0., lo, hi); }
    gr->SetMarkerStyle(mk); gr->SetMarkerSize(1.5); gr->SetMarkerColor(col); gr->SetLineColor(col); gr->SetLineWidth(2);
    gr->Draw("pz same"); return gr;
  };
  // points at the category centre (no horizontal offsets); distinct shapes keep them readable
  auto gTot = graph(cTot, markFilledCircle,  0., [&](int i, double &y, double &lo, double &hi){ y = tot[i].e; lo = tot[i].lo; hi = tot[i].hi; });
  auto gObj = graph(cObj, markOpenSquare,    0., [&](int i, double &y, double &lo, double &hi){ y = obj[i].e; lo = obj[i].lo; hi = obj[i].hi; });
  auto gId  = graph(cId,  markOpenDiamond,   0., [&](int i, double &y, double &lo, double &hi){ y = idS[i].e; lo = idS[i].lo; hi = idS[i].hi; });
  auto gDat = graph(cDat, markFilledDiamond, 0., [&](int i, double &y, double &lo, double &hi){ y = tnpAll[i]; lo = hi = hypot(tnpAllStat[i], tnpAllSyst[i]); });
  gDat->SetMarkerSize(2.0);
  TLegend *leg = makeLegend(0.17, 0.04, 0.62, 0.36, 0.042);
  leg->AddEntry(gTot, "simulation, tight | gen (in use)", "pe");
  leg->AddEntry(gObj, "simulation, object step (reco #mu | gen)", "pe");
  leg->AddEntry(gId,  "simulation, ID step (tight | reco #mu)", "pe");
  leg->AddEntry(gDat, "data tag and probe (tight | reco #mu)", "pe");
  leg->Draw();
  TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.045);
  t.DrawLatex(0.17, 0.86, "#it{p}_{T}^{#mu} > 15 GeV, |#it{#eta}^{#mu}| < 2.0");

  g.at(0, 1)->cd();
  TH1F *fr2 = gPad->DrawFrame(0., 0.94, N, 1.12);
  fr2->GetXaxis()->SetNdivisions(N, false); fr2->GetXaxis()->SetLabelSize(0.);
  fr2->GetYaxis()->SetLabelSize(0.075); fr2->GetYaxis()->SetNdivisions(504);
  fr2->GetYaxis()->SetTitle("SF_{ID} = data / sim."); fr2->GetYaxis()->SetTitleSize(0.075); fr2->GetYaxis()->SetTitleOffset(0.75);
  fr2->GetXaxis()->SetTickLength(0.02); fr2->GetYaxis()->SetTickLength(0.012);
  TLine *one2 = new TLine(0., 1., N, 1.); one2->SetLineStyle(7); one2->SetLineColor(kGray+2); one2->Draw();
  TLine *sep2 = new TLine(1., 0.94, 1., 1.12); sep2->SetLineStyle(3); sep2->SetLineColor(kGray+2); sep2->Draw();
  graph(cDat, markFilledDiamond, 0., [&](int i, double &y, double &lo, double &hi){ y = sf[i]; lo = hi = sfErr[i]; })->SetMarkerSize(2.0);
  TLatex tl; tl.SetTextFont(42); tl.SetTextSize(0.080); tl.SetTextAlign(23);
  for(int i = 0; i < N; i++) tl.DrawLatex(i + 0.5, 0.94 - 0.012, lab[i]);
  g.cmsLabel(cv, "Internal", "#sqrt{#it{s}_{NN}} = 5.02 TeV");
  gSystem->mkdir("../../figures/muonReconstructionEfficiency", true);
  savePdfTight(cv, "../../figures/muonReconstructionEfficiency/muonEffSteps_MCvsTnP.pdf");
}
