// The CSVv2-cut fit grid (plotPtRelCSVv2Cut_fitGrid_PF.C, included, unchanged) with the b template at the
// NATURAL g->bb share (gsShift = 0) instead of natural + 0.175 (2026-11-09, user: "What do the fits look like
// if we just used the natural share?"). Figure: figures/bPurity/PFJets_PbPb/csvV2/fitGrid_wp<cut>_fit<max>_gsNatural.pdf
// Usage, from src/plots/bPurity/:  root -l -b -q 'plotPtRelCSVv2Cut_fitGrid_gsNatural_PF.C(0.54, 5.0)'
#include "plotPtRelCSVv2Cut_fitGrid_PF.C"
void plotPtRelCSVv2Cut_fitGrid_gsNatural_PF(double wp = 0.54, double fitMax = 5.0){
  p2d::gsShift = 0.; p2d::gsMult = 0.; fitGridTag = "_gsNatural";
  plotPtRelCSVv2Cut_fitGrid_PF(wp, fitMax);
}
