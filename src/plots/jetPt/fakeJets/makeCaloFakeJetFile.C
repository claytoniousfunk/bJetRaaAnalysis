// Calo-jet fake-jet files for calculateJetsPerZ.cc, in the same format as the
// PF one (makeFakeJetFile.C): h_fakeJets_C0..C4, fake jets per event vs
// corrected pT, 0-500 GeV on the scans' 5 GeV grid, coarse classes from the
// ultraFine slices (raw counts and event counts summed separately, then
// divided). C0 is the scan's own inclusive histogram.
//
// Source: the mixed-event tower-level PU subtraction scan,
// h_fastJetPt_towerPUSub_JEC (JEC_Calo, the same correction as the calo
// MinBias spectrum the fakes are subtracted from).
//
// Two files:
//   fakeJets_caloTowerPUSub.root
//       the mixed-event fakes as they are. Above ~50-60 GeV corrected these are
//       dominated by the cell-mixing artifact -- real-jet towers copied into the
//       mixed event, a pT-independent ~10% of the real jet rate in every class
//       (see plotTowerPUSubFakeJets.C, explainCellMixingArtifact.C).
//   fakeJets_caloTowerPUSub_plateauRemoved.root
//       mixed fakes minus f_plateau x (real jets per event), floored at zero.
//       f_plateau is the mixed/real ratio over [platLo, platHi] in that class,
//       where it is flat. Assumes the artifact is the same fraction of real
//       jets at every pT -- which is what a copied-tower contribution on a
//       power-law spectrum gives -- so what is left is the combinatorial part.
//       It is an estimate of the artifact, not a removal of it at the source;
//       the pool-jet veto in the scan is the real fix.
// "Real jets" = h_inclRecoJetPt of the same mixed-event scan: the forest
// akPu4Calo jets of the real events, same weights and JEC.
//
// Usage: root -l -b -q 'makeCaloFakeJetFile.C'
// Run from: src/plots/jetPt/fakeJets/

#include "TFile.h"
#include "TH1D.h"
#include "TSystem.h"

void makeCaloFakeJetFile(
  const char *mixedPath = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/PbPb/PbPb_MinBias_Part1_caloJets_mu12_pTmu-15to999_tight_jetTrkMaxFilter_WDecayFilter_mixedEventPFClustering_fastJetResamples-100_pseudoJetCandPtMin-0.0_towers_etMin-0.30_etaCluster-3.0_towerPUSubVeto_bkgMapOverride_2026-10-3_ultraFineCentBins.root",
  double platLo = 80., double platHi = 200.)
{
  const char *outDir = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/fakeJets/";
  TFile *fM = TFile::Open(mixedPath);
  if(!fM || fM->IsZombie()){ printf("ERROR: cannot open mixed-event file\n"); return; }

  const int sliceLo[5] = {0, 1, 3, 7, 11};
  const int sliceHi[5] = {0, 2, 6, 10, 16};

  TFile *fA = TFile::Open(Form("%sfakeJets_caloTowerPUSub.root", outDir), "RECREATE");
  TFile *fB = TFile::Open(Form("%sfakeJets_caloTowerPUSub_plateauRemoved.root", outDir), "RECREATE");

  printf("  class  N_events     f_plateau[%.0f,%.0f]  fakes/evt >50 GeV: as-is   plateau-removed\n", platLo, platHi);
  for(int ci = 0; ci <= 4; ci++){
    TH1D *fk = nullptr, *rl = nullptr; double nEvt = 0.;
    for(int si = sliceLo[ci]; si <= sliceHi[ci]; si++){
      TH1D *a = nullptr, *b = nullptr, *vz = nullptr;
      fM->GetObject(Form("h_fastJetPt_towerPUSub_JEC_C%d", si), a);
      fM->GetObject(Form("h_inclRecoJetPt_C%d", si), b);
      fM->GetObject(Form("h_vz_C%d", si), vz);
      if(!a || !b || !vz){ printf("ERROR: slice C%d missing\n", si); return; }
      if(!fk){ fk = (TH1D*) a->Clone(Form("fk_%d", ci)); rl = (TH1D*) b->Clone(Form("rl_%d", ci));
               fk->SetDirectory(nullptr); rl->SetDirectory(nullptr); }
      else { fk->Add(a); rl->Add(b); }
      nEvt += vz->Integral();
    }
    // plateau fraction, from counts before any normalisation
    const int bLo = fk->FindBin(platLo + 1e-6), bHi = fk->FindBin(platHi - 1e-6);
    const double fPlat = rl->Integral(bLo, bHi) > 0. ? fk->Integral(bLo, bHi) / rl->Integral(bLo, bHi) : 0.;

    fk->Scale(1. / nEvt); rl->Scale(1. / nEvt);
    TH1D *hA = (TH1D*) fk->Clone(Form("h_fakeJets_C%d", ci)); hA->SetDirectory(nullptr);
    TH1D *hB = (TH1D*) fk->Clone(Form("h_fakeJets_C%d", ci)); hB->SetDirectory(nullptr);
    hB->Add(rl, -fPlat);
    for(int b = 0; b <= hB->GetNbinsX() + 1; b++)
      if(hB->GetBinContent(b) < 0.){ hB->SetBinContent(b, 0.); hB->SetBinError(b, 0.); }
    hA->SetTitle(Form("calo fake jets per event, mixed-event tower PU sub, C%d", ci));
    hB->SetTitle(Form("calo fake jets per event, plateau (f=%.3f) removed, C%d", fPlat, ci));

    const int b50 = hA->FindBin(50. + 1e-6);
    printf("  C%d  %10.0f  %16.3f  %22.4e  %15.4e\n", ci, nEvt, fPlat,
           hA->Integral(b50, hA->GetNbinsX() + 1), hB->Integral(b50, hB->GetNbinsX() + 1));
    fA->cd(); hA->Write();
    fB->cd(); hB->Write();
  }
  fA->Close(); fB->Close();
  printf("\n  wrote %sfakeJets_caloTowerPUSub{,_plateauRemoved}.root\n", outDir);
}
