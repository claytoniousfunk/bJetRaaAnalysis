// Fake (combinatorial) calo jets from the mixed-event tower-level PU subtraction,
// and what subtracting them does to the stitched calo-jet spectra.
//
// INPUTS
//   mixed  the mixed-event PbPb_caloTowerAnalyzer.C scan with doTowerPUSub:
//          h_fastJetPt_towerPUSub_JEC = jets surviving akPu-style subtraction
//          in cell-by-cell mixed events (fills at w / nMixedResamples, so per
//          event after dividing by h_vz); h_inclRecoJetPt = the forest akPu4Calo
//          jets of the SAME real events, same weights. Their ratio is a
//          normalisation-free fake fraction.
//   stitched  jetsPerZ_caloJets_10pctBins.C output: spectrum_<class>, the
//          Jet80+Jet100 stitched forest calo-jet spectra in Jet100 trigger
//          units, 10% classes, 120-500 GeV.
// Subtraction: spectrum x (1 - f), with f = fakes / forest jets in the same
// pT bin and the same 10% class (two ultraFine slices). Using the fraction
// avoids converting per-event fakes into trigger units.
//
// READ BEFORE USING THE NUMBERS -- the high-pT "fakes" are not fakes.
// Cell-by-cell mixing copies individual towers, including the cores of real
// hard jets in the pool events, so a mixed event carries about one real
// event's worth of hard-jet towers, decorrelated. A single 30-60 GeV jet-core
// tower clusters into a "jet" by itself. Two checks on the local MinBias
// forest (2026-10-01, 0-30%):
//   * mixed jets above 25 GeV raw carry 35% of their pT in one tower, against
//     21% for real jets, with fewer constituents (15.6 vs 21.5);
//   * vetoing pool cells within dR < 0.4 of real pool-event jets above 10 GeV
//     cuts the mixed/real ratio from 0.17 to 0.002 at 25-30 GeV raw and to 0
//     above, while keeping a combinatorial component at 15-20 GeV.
// In the pre-veto scans (2026-09-30 and earlier) that artifact was a fraction
// of ~0.10, FLAT from ~60 GeV corrected to 300 GeV in every class, peripheral
// included -- where a ~1 GeV per-cone background cannot make a 200 GeV fake.
// The 2026-10-03 scan vetoes pool cells within dR < 0.4 of real pool-event
// jets (pT min per slice, 40 to 10 GeV): the plateau is gone, the mixed
// spectrum ends near 110 GeV in 0-10% and near 50 GeV in 50-80%, and the
// "subtracted" stitched spectra below are a genuine (small) fake correction.
//
// Figures (figures/jetKinematics/fakeJets/):
//   towerPUSub_fakeJets_<class>.pdf     fakes and forest jets per event, and
//                                        the fraction, per coarse class
//   towerPUSub_fakeSubStitched.pdf       subtracted / stitched = 1 - f per
//                                        stitched bin, nine 10% classes (the
//                                        spectra themselves differ by too little
//                                        to see on a log axis)
//
// Usage: root -l -b -q 'plotTowerPUSubFakeJets.C'
// Run from: src/plots/jetPt/fakeJets/

#include <vector>
#include "TFile.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TPad.h"
#include "TLatex.h"
#include "TSystem.h"
#include "TNamed.h"
#include "../../../../headers/plotting/plotStyle.h"
#include "../../../../headers/plotting/coarseCent.h"
#include "../../../../headers/plotting/ratioPanel.h"

namespace {

const char *repo   = "/home/clayton/Analysis/code/bJetRaaAnalysis/";
const char *outDir = "../../../../figures/jetKinematics/fakeJets/";

// sum of ultraFine slices lo..hi of a TH1D; nullptr if any is missing
TH1D* sliceSum(TFile *f, const char *base, int lo, int hi, const char *name)
{
  TH1D *s = nullptr;
  for(int i = lo; i <= hi; i++){
    TH1D *h = nullptr; f->GetObject(Form("%s_C%d", base, i), h);
    if(!h){ if(s) delete s; return nullptr; }
    if(!s){ s = (TH1D*) h->Clone(name); s->SetDirectory(nullptr); }
    else s->Add(h);
  }
  return s;
}

double sliceEvents(TFile *f, int lo, int hi)
{
  double n = 0.;
  for(int i = lo; i <= hi; i++){
    TH1D *h = nullptr; f->GetObject(Form("h_vz_C%d", i), h);
    if(!h) return -1.;
    n += h->Integral();
  }
  return n;
}

} // namespace

void plotTowerPUSubFakeJets(
  const char *mixedPath = "rootFiles/scanningOuput/PbPb/PbPb_MinBias_Part1_caloJets_mu12_pTmu-15to999_tight_jetTrkMaxFilter_WDecayFilter_mixedEventPFClustering_fastJetResamples-100_pseudoJetCandPtMin-0.0_towers_etMin-0.30_etaCluster-3.0_towerPUSubVeto_bkgMapOverride_2026-10-3_ultraFineCentBins.root",
  const char *stitchPath = "src/newFractionCalculation/rootFiles/JetsPerZ/jetsPerZ_caloJets_10pctBins.root")
{
  initPlotStyle();
  gSystem->mkdir(outDir, kTRUE);

  TFile *fm = TFile::Open(Form("%s%s", repo, mixedPath));
  TFile *fs = TFile::Open(Form("%s%s", repo, stitchPath));
  if(!fm || fm->IsZombie() || !fs || fs->IsZombie()){ printf("ERROR: input did not open\n"); return; }
  TNamed *prov = nullptr; fm->GetObject("provenance", prov);
  if(!prov || !TString(prov->GetTitle()).Contains("cell-by-cell mixed events")){
    printf("ERROR: %s is not a mixed-event doTowerPUSub scan\n", mixedPath); return;
  }

  // ===================== 1. fake jets per coarse class =====================
  const double e[] = {20, 25, 30, 35, 40, 45, 50, 60, 70, 80, 100, 120, 150, 200, 300};
  const int ne = sizeof(e)/sizeof(double) - 1;
  // forest jets are complete only above ~10 GeV raw and corrected > 20: from
  // 40 GeV corrected (see plotTowerJetsVsForestCaloJets.C); fraction from there
  const double fracMin = 40.;

  printf("\n  fake fraction = mixed-event tower-PU-sub jets / forest akPu4Calo jets, corrected pT\n");
  for(int ci = 0; ci < NCoarse; ci++){
    const double nEvt = coarseEvents(fm, ci);
    TH1D *fk0 = coarseSum1(fm, "h_fastJetPt_towerPUSub_JEC", ci, Form("fk0_%d", ci));
    TH1D *rl0 = coarseSum1(fm, "h_inclRecoJetPt",            ci, Form("rl0_%d", ci));
    if(!fk0 || !rl0 || nEvt <= 0.){ printf("  ERROR: inputs missing for %s\n", coarseLabel[ci]); continue; }
    TH1D *fk = rebinTo(fk0, ne, e, Form("fk_%d", ci));
    TH1D *rl = rebinTo(rl0, ne, e, Form("rl_%d", ci));
    TH1D *fr = makeRatio(fk, rl, Form("fr_%d", ci), RatioErr::kBoth);   // counts, before the density
    for(int b = 1; b <= fr->GetNbinsX(); b++)
      if(fr->GetBinLowEdge(b) < fracMin - 1e-6){ fr->SetBinContent(b, kAbsent); fr->SetBinError(b, 0.); }
    printf("  %-7s", coarseLabel[ci]);
    for(int b = 1; b <= fr->GetNbinsX(); b++)
      if(fr->GetBinContent(b) > kAbsent) printf(" %3.0f:%.3f", fr->GetBinLowEdge(b), fr->GetBinContent(b));
    printf("\n");

    for(TH1D *h : {fk, rl}){ h->Scale(1./nEvt); h->Scale(1., "width"); }

    TCanvas *c = new TCanvas(Form("c_fk_%d", ci), "", 700, 800);
    TPad *top, *bot;
    splitPads(top, bot);
    top->cd(); top->SetLogy();   // falls ~6 decades; zero bins are simply absent
    styleH(rl, hexData, markFilledCircle, 1.0);
    styleH(fk, hexMixed, markOpenSquare, 1.0);
    rl->SetTitle(""); rl->GetXaxis()->SetLabelSize(0.);
    rl->GetYaxis()->SetTitle("1/N_{evt} dN/d#it{p}_{T} [GeV^{-1}]");
    rl->GetYaxis()->SetTitleSize(0.055); rl->GetYaxis()->SetLabelSize(0.045);
    rl->GetYaxis()->SetTitleOffset(1.35);
    // shown range: the analysis region's low side, where the fakes live
    const double xShowLo = 50., xShowHi = 150.;
    double mn = 1e30, mx = 0.;
    for(TH1D *h : {fk, rl}) for(int b = 1; b <= h->GetNbinsX(); b++){
      if(h->GetXaxis()->GetBinUpEdge(b) <= xShowLo || h->GetXaxis()->GetBinLowEdge(b) >= xShowHi) continue;
      if(h->GetBinContent(b) > 0.) mn = TMath::Min(mn, h->GetBinContent(b));
      mx = TMath::Max(mx, h->GetBinContent(b));
    }
    rl->SetMaximum(mx * 50.);
    rl->SetMinimum(mn * 0.3);
    rl->GetXaxis()->SetRangeUser(xShowLo, xShowHi);
    rl->Draw("E"); fk->Draw("E SAME");
    TLegend *lg = makeLegend(0.42, 0.73, 0.93, 0.85, 0.040);
    lg->AddEntry(rl, "forest akPu4Calo (real events)", "pl");
    lg->AddEntry(fk, "mixed events, tower-level PU sub", "pl");
    lg->Draw();
    TLatex l; l.SetNDC(); l.SetTextSize(0.047);
    l.DrawLatex(0.21, 0.86, Form("PbPb %s", coarseLabel[ci]));
    l.SetTextSize(0.038);

    bot->cd();
    styleH(fr, hexMixed, markOpenSquare, 1.0);
    styleRatioAxes(fr, "corrected #it{p}_{T} [GeV]", "fake fraction");
    fr->SetMinimum(0.);
    fr->SetMaximum(1.1 * ratioMax(fr, rl, TMath::Max(fracMin, xShowLo), xShowHi, 0.3, 0.));
    fr->GetXaxis()->SetRangeUser(xShowLo, xShowHi);
    fr->Draw("E");
    // (the 0.10 reference line marked the cell-mixing plateau of the pre-veto scans; gone with the veto)
    savePdfTight(c, Form("%stowerPUSub_fakeJets_%s.pdf", outDir, coarseTag[ci]));
  }

  // ============ 2. apply to the stitched 10% spectra (and why not) ===========
  const int NCls = 9;
  const char *tag[NCls] = {"0to10","10to20","20to30","30to40","40to50","50to60","60to70","70to80","80to90"};
  const char *lab[NCls] = {"0-10%","10-20%","20-30%","30-40%","40-50%","50-60%","60-70%","70-80%","80-90%"};

  TCanvas *cs = new TCanvas("cs", "", 1500, 1200);
  cs->Divide(3, 3, 0., 0.);
  printf("\n  stitched spectra x (1 - f): f per stitched bin [120,150,200,300,500]\n");
  printf("  %-7s %s\n", "class", "f per bin (stat err)");
  for(int k = 0; k < NCls; k++){
    TH1D *sp = nullptr; fs->GetObject(Form("spectrum_%s", tag[k]), sp);
    TH1D *fk0 = sliceSum(fm, "h_fastJetPt_towerPUSub_JEC", 2*k+1, 2*k+2, Form("sfk0_%d", k));
    TH1D *rl0 = sliceSum(fm, "h_inclRecoJetPt",            2*k+1, 2*k+2, Form("srl0_%d", k));
    if(!sp || !fk0 || !rl0){ printf("  %s: missing input\n", lab[k]); continue; }
    const int nb = sp->GetNbinsX();
    std::vector<double> ed(nb + 1);
    for(int b = 1; b <= nb + 1; b++) ed[b-1] = sp->GetBinLowEdge(b);
    TH1D *fk = rebinTo(fk0, nb, &ed[0], Form("sfk_%d", k));
    TH1D *rl = rebinTo(rl0, nb, &ed[0], Form("srl_%d", k));
    TH1D *f  = makeRatio(fk, rl, Form("sf_%d", k), RatioErr::kBoth);
    TH1D *before = (TH1D*) sp->Clone(Form("before_%d", k)); before->SetDirectory(nullptr);
    TH1D *after  = (TH1D*) sp->Clone(Form("after_%d", k));  after->SetDirectory(nullptr);
    printf("  %-7s", lab[k]);
    for(int b = 1; b <= nb; b++){
      // f undefined (no MinBias forest jets in the bin): left unsubtracted, printed as n/a
      const double fv = (f->GetBinContent(b) > kAbsent) ? f->GetBinContent(b) : 0.;
      const double fe = f->GetBinError(b);
      after->SetBinContent(b, sp->GetBinContent(b) * (1. - fv));
      after->SetBinError(b, TMath::Sqrt(TMath::Power(sp->GetBinError(b) * (1. - fv), 2) +
                                        TMath::Power(sp->GetBinContent(b) * fe, 2)));
      if(f->GetBinContent(b) > kAbsent) printf("  %3.0f-%3.0f: %.3f (%.3f)", ed[b-1], ed[b], fv, fe);
      else                               printf("  %3.0f-%3.0f:   n/a        ", ed[b-1], ed[b]);
    }
    printf("\n");

    // what the subtraction does: subtracted / stitched = 1 - f
    TH1D *eff = makeRatio(after, before, Form("eff_%d", k), RatioErr::kNumerator);
    for(int b = 1; b <= nb; b++){
      // no forest jets in this bin of the MinBias scan: f is undefined, not 0
      if(f->GetBinContent(b) <= kAbsent){ eff->SetBinContent(b, kAbsent); eff->SetBinError(b, 0.); }
      else eff->SetBinError(b, f->GetBinError(b));   // stat of f only
    }
    cs->cd(k + 1);
    gPad->SetLeftMargin(0.17); gPad->SetBottomMargin(0.14);
    gPad->SetRightMargin(0.03); gPad->SetTopMargin(0.03);
    styleH(eff, hexMixed, markOpenSquare, 1.0);
    eff->SetTitle("");
    eff->GetXaxis()->SetTitle("corrected #it{p}_{T} [GeV]");
    eff->GetYaxis()->SetTitle("subtracted / stitched");
    eff->GetXaxis()->SetTitleSize(0.055); eff->GetYaxis()->SetTitleSize(0.055);
    eff->GetXaxis()->SetLabelSize(0.05);  eff->GetYaxis()->SetLabelSize(0.05);
    eff->GetYaxis()->SetTitleOffset(1.5);
    eff->SetMinimum(0.); eff->SetMaximum(1.3);
    eff->Draw("E");
    TLine *one = new TLine(ed[0], 1., ed[nb], 1.); one->SetLineStyle(2); one->SetLineColor(kGray+2); one->Draw();
    TLatex l; l.SetNDC(); l.SetTextSize(0.07);
    l.DrawLatex(0.22, 0.20, lab[k]);
  }
  cs->cd(0);
  TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.012);
  t.DrawLatex(0.005, 0.003, "f = mixed-event jets / forest jets");
  savePdfTight(cs, Form("%stowerPUSub_fakeSubStitched.pdf", outDir));
  printf("\n  figures in %s\n", outDir);
}
