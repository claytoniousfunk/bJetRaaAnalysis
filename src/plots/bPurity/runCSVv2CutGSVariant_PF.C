// Driver: the CSVv2-cut b-purity fits (pp + the four PbPb classes, every working point) with the b template's
// g->bb share changed, written under a name tag so the nominal fit outputs are untouched (2026-11-11, user:
// "now again with natural g->bb share", for the inclusive b-jet fraction at every working point,
// studyCSVv2BJetFraction_gsNat_PF.C).
//
//   mode "nat"     natural share,          tag _gsNatNoFakeSub
//   mode "rel"     natural x 1.175 (relative, the nominal share since 2026-11-09), tag _gsRelNoFakeSub
//   mode "absRef"  natural + 0.175 (abs.), tag _gsAbsNoFakeSub   (the 11-02 fit settings, re-run with today's code:
//                                                                   the reference the natural run is divided by)
// Both switch OFF the PbPb uncorrelated muon-jet pair subtraction (fakeSubPerEvt), as on 11-02, so the only
// difference from the 11-02 CSVv2 chains is the g->bb share.
//
// Outputs: rootFiles/bPurityResults/ptRelCSVv2Cut_PF_pp_fit5<tag>.root, ptRelCSVv2Cut_PF_PbPb_wp<cut>_fit5<tag>.root
// Then:    makeCSVv2PurityFile_pp_PF.C(5.0, "<tag>"), makeCSVv2PurityFile_PF_PbPb.C(5.0, "<tag>")
//          -> bPuritySys_total_PFJets_pp_csvV2<wp><tag>.root, bPuritySys_PFJets_PbPb_csvV2<wp><tag>.root,
//          read by the chain with BJET_PURITY_VARIANT=csvV2_<wp><tag> (e.g. csvV2_loose_gsNatNoFakeSub).
// Usage, from src/plots/bPurity/:  root -l -b -q 'runCSVv2CutGSVariant_PF.C("nat")'
#include "fitPtRelCSVv2Cut_PF_PbPb.C"

void runCSVv2CutGSVariant_PF(TString mode = "nat"){
  TString dummy;
  if(mode == "nat"){ p2d::setGSMode("nat", dummy); p2d::inputTag = "_gsNatNoFakeSub"; }
  else if(mode == "rel"){ p2d::gsMult = 1.175; p2d::gsShift = 0.; p2d::inputTag = "_gsRelNoFakeSub"; printf("b template g->bb share: natural x 1.175\n"); }
  else if(mode == "absRef"){ p2d::setGSMode("abs", dummy); p2d::inputTag = "_gsAbsNoFakeSub"; }
  else { printf("ERROR: mode nat | rel | absRef\n"); return; }
  pbc::fakeSubPerEvt = false;
  printf("g->bb mode %s, PbPb fake-pair subtraction OFF, outputs tagged %s\n", mode.Data(), p2d::inputTag.Data());
  fitPtRelCSVv2Cut_pp_PF(5.0);
  for(double wp : {0.54, 0.84, 0.90, 0.96}) fitPtRelCSVv2Cut_PF_PbPb(wp, 5.0);
}
