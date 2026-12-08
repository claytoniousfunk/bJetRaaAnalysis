// Leak-corrected twin of fakeJets.root (2026-10-13): the mixed-event fake-jet
// estimate minus the real-jet LEAKAGE it carries.
//
// WHY. The fake / MinBias fraction sits on a flat plateau of 0.030 +- 0.003 at
// every pT and in every class (10-30, 30-50 and 50-80% from 60 GeV up, 0-10%
// above 100 GeV). A combinatorial rate cannot be flat in pT nor independent of
// centrality. The mixed event draws one event's worth of candidates from a pool
// of 100 same-centrality events, so a hundred events' worth of real-jet leading
// fragments, each drawn at ~1%, lands in it at about the real-jet rate -- each
// fragment alone, clustered by anti-kT on its own and scaled up by the JEC.
// Convolved with the power-law spectrum this is a constant fraction of the real
// spectrum: in the peripheral 5% slices the "fake" rate at 60-80 GeV equals the
// rate of pool candidates above 50 GeV slice by slice (5.1 vs 5.8, 2.9 vs 3.7,
// 1.2 vs 1.5, 0.76 vs 0.69 per 1e5 events in slices 11, 12, 14, 15).
//
// CORRECTION. true fakes = mixed-event estimate - fLeak x MinBias (per event, the
// chain's calo-matched MinBias scan summed into the class), floored at 0.
// fLeak = 0.030, the plateau fitted over all classes (plateau.C of 2026-10-13;
// 0.042 +- 0.013 / 0.030 +- 0.003 / 0.032 +- 0.006 / 0.019 +- 0.011 per class,
// consistent with one value, as the mechanism predicts).
//
// NOT the chain's input: calculateJetsPerZ.cc still reads fakeJets.root. The
// leak over-subtracts ~3% of genuine jets at every pT in every class (inclusive
// R_Z low by ~3%, b / incl high by ~3%), inside the fakeJets systematic whose
// envelope includes no subtraction. Switch fakeJetsPath to this file to correct it.
//
// Output: rootFiles/fakeJets/fakeJets_leakSub.root, h_fakeJets_C1..C4 (C0 copied)
// Usage: root -l -b -q makeFakeJetFile_leakSub.C   (from src/plots/jetPt/pseudoJets/)
#include "../../../../headers/plotting/coarseCent.h"
#include "TFile.h"
#include "TH1D.h"
#include "TNamed.h"

const double fLeak = 0.030;

void makeFakeJetFile_leakSub(){
  const char *repo = "/home/clayton/Analysis/code/bJetRaaAnalysis";
  TFile *ff = TFile::Open(Form("%s/rootFiles/fakeJets/fakeJets.root", repo));
  TFile *fm = TFile::Open(Form("%s/rootFiles/scanningOuput/PbPb/PbPb_MinBias_Part1_manualJEC_caloJetMatched_mu12_pTmu-15to999_tight_mu12TriggerEfficiencyCorrection_jetTrkMaxFilter_WDecayFilter_2026-10-6_ultraFineCentBins.root", repo));
  if(!ff || !fm){ printf("ERROR: an input did not open\n"); return; }
  TFile *fo = TFile::Open(Form("%s/rootFiles/fakeJets/fakeJets_leakSub.root", repo), "RECREATE");
  for(int c = 0; c <= 4; c++){
    TH1D *fk = nullptr; ff->GetObject(Form("h_fakeJets_C%d", c), fk);
    if(!fk){ printf("ERROR: h_fakeJets_C%d missing\n", c); return; }
    TH1D *o = (TH1D*) fk->Clone(Form("h_fakeJets_C%d", c)); o->SetDirectory(nullptr);
    if(c >= 1){
      TH1D *mb = coarseSum1(fm, "h_inclRecoJetPt", c - 1, "leak"); const double nev = coarseEvents(fm, c - 1, "h_vz");
      if(!mb || nev <= 0.){ printf("ERROR: MinBias class %d\n", c); return; }
      if(mb->GetNbinsX() != o->GetNbinsX() || fabs(mb->GetXaxis()->GetXmin() - o->GetXaxis()->GetXmin()) > 1e-6){ printf("ERROR: binning mismatch, class %d (%d vs %d bins)\n", c, mb->GetNbinsX(), o->GetNbinsX()); return; }
      double removed = 0., before = 0.;
      for(int b = 1; b <= o->GetNbinsX(); b++){
        const double f = o->GetBinContent(b), leak = fLeak*mb->GetBinContent(b)/nev;
        before += f;
        const double v = TMath::Max(0., f - leak);
        removed += f - v;
        o->SetBinContent(b, v);
        o->SetBinError(b, hypot(o->GetBinError(b), fLeak*mb->GetBinError(b)/nev));
      }
      printf("%s: per-event fake integral %.3e -> %.3e (%.1f%% removed as leakage)\n", coarseLabel[c-1], before, before - removed, 100.*removed/before);
    }
    fo->cd(); o->Write();
  }
  TNamed info("info", Form("fakeJets.root minus fLeak = %.3f x the per-event MinBias spectrum (calo-matched 2026-10-6 scan, class sum), floored at 0: the real-jet leading-fragment leakage of the mixed-event estimate removed (makeFakeJetFile_leakSub.C, 2026-10-13). C0 copied uncorrected.", fLeak));
  info.Write(); fo->Close();
  printf("written rootFiles/fakeJets/fakeJets_leakSub.root\n");
}
