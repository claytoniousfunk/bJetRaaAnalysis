// MinBias-equivalent event count N_MB of the PbPb jet sample per coarse class,
// measured two ways from OUR data, against the luminosity-based N_MB that the
// published-Z normalization and inclusiveJetRAA_PF.C use (2026-11-09).
//
// The nominal inclusive chain (inclusiveJetsPerZSys_PF.C, MBcaloMatched) stitches
// MinBias -> Jet80 -> Jet100 in Jet100-sample units. The MinBias leg enters per
// MinBias event, scaled by k_MB, so k_MB IS the number of MinBias events the
// Jet100 sample is worth in that class:
//   spectrum   k_MB of the nominal stitch (Jet80 matched to Jet100 above the
//              Jet100 edge, MinBias matched to the scaled Jet80 in the MinBias window)
//   counts     k_MB = N_evt(Jet100) / f(MinBias events with the Jet100 bit), the
//              event-count stitch (studyStitchByEventCount_PF.C)
//   lumi       N_MB = 11.78e9 / 0.9 x lumiAA / 1.696 x (class width), pubZ::nMB100()
// spectrum / lumi != 1 means the jet sample's normalization differs from what the
// luminosity says (the HardProbes list is ~2.2% short of SingleMuon, memory
// dataset-lumi-crosscheck); it rescales R_AA (and R_Z) of that class directly.
// 0-10%: the HLT jet triggers are |eta| < 1.5, so the count k_MB is not expected to
// agree with the spectrum one there (studyStitchByEventCount_PF.C: 0.886).
//
// Usage (from src/calculateJetsPerZ/):
//   root -l -b -q -e 'gSystem->Load("/home/clayton/Programs/RooUnfold/build/libRooUnfold.so");' checkNMBFromStitch_PF.C+
// Output: rootFiles/systematics/nMBFromStitch_PF.root (TVectorD nMBspectrum, nMBcount,
//         nMBlumi, index 1..4 = 0-10 .. 50-80%), read by inclusiveJetRAA_PF.C
#include "inclusiveJetsPerZSys_PF.C"

void checkNMBFromStitch_PF(){
  // the MBcaloMatched setup of inclusiveJetsPerZSys_PF(true, "MBcaloMatched", ...)
  modeMB = true; nomFloor = 60.; centMode = ""; trigAA = "plain";
  evtCountStitch = true;              // loadInputs() then also computes the event-count k_MB
  if(!loadInputs()) return;
  const Opts nomO;
  TVectorD vS(NS), vC(NS), vL(NS);
  printf("\nMinBias-equivalent events of the Jet100 sample, per class (1e9)\n");
  printf("  class     spectrum k_MB   count k_MB (+- stat)   lumi N_MB   spectrum/lumi  count/lumi  spectrum/count\n");
  for(int s = 1; s < NS; s++){
    evtCountStitch = false; TH1D *a = stitch(s, nomO, Form("chkS_%d", s)); const double kS = lastKMB[s]; delete a;
    evtCountStitch = true;  TH1D *b = stitch(s, nomO, Form("chkC_%d", s)); const double kC = lastKMB[s]; delete b;
    const double nL = pubZ::nMB100() * 0.05 * (coarseSliceHi[s-1] - coarseSliceLo[s-1] + 1);
    vS[s] = kS; vC[s] = kC; vL[s] = nL;
    printf("  %-8s  %10.4f      %10.4f (+-%.1f%%)   %10.4f   %10.4f   %9.4f   %9.4f\n", sysLabel[s], kS/1e9, kC/1e9, 100.*cntKMBrel[s],
           nL/1e9, kS/nL, kC/nL, kS/kC);
  }
  TFile fo("../../rootFiles/systematics/nMBFromStitch_PF.root", "RECREATE");
  vS.Write("nMBspectrum"); vC.Write("nMBcount"); vL.Write("nMBlumi");
  TNamed("info", "MinBias-equivalent events of the PbPb Jet100 sample per coarse class (index 1..4 = 0-10 .. 50-80%): nominal spectrum-stitch k_MB, event-count k_MB, luminosity-based pubZ::nMB100() x width; checkNMBFromStitch_PF.C").Write();
  fo.Close();
  printf("wrote ../../rootFiles/systematics/nMBFromStitch_PF.root\n");
}
