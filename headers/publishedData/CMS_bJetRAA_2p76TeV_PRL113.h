#pragma once
// CMS b-jet R_AA, PbPb 2.76 TeV (150 ub^-1) / pp (5.3 pb^-1), anti-kt R = 0.3
// calo jets, |eta| < 2, secondary-vertex b tagging, 0-100% centrality.
// "Evidence of b-jet quenching in PbPb collisions at 2.76 TeV", PRL 113 (2014)
// 132301, arXiv:1312.4198 (CMS-HIN-12-003). HEPData ins1269454 Table 7
// (10.17182/hepdata.68931.v1/t7), downloaded 2026-10-12. Errors: stat, syst
// (point to point), plus global 3.6% (pp) and 5.7% (<T_AA>) not in the point errors.
namespace cmsBRAA276 {
const int    nPt = 5;
const double ptEdges[nPt + 1] = {80., 90., 110., 130., 170., 250.};
const double raa[nPt]  = {0.4555, 0.4376, 0.5968, 0.6556, 0.5322};
const double stat[nPt] = {0.0423, 0.0412, 0.0594, 0.0755, 0.1240};
const double syst[nPt] = {0.0727, 0.0803, 0.1016, 0.1171, 0.1107};
const double globalPP = 0.036, globalTAA = 0.057;   // relative, fully correlated
}
