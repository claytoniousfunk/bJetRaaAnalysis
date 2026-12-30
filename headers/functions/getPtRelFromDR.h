#pragma once
// Muon pTrel written in terms of the muon-jet dR (2026-12-30), leading correction in dEta:
//   pTrel = pT(mu) * dR * [1 + 0.5 * dEta * tanh(eta_jet)],   dEta = eta_mu - eta_jet (SIGNED)
// Small-angle expansion of the exact getPtRel(); neglected terms are of relative order dR^2. Against the exact value,
// flat toy over dR < 0.4, |eta_jet| < 1.6: rms 1%, at most 5% (without the bracket at most 19%).
// Use getPtRel() for the pTrel of a muon-jet pair as reconstructed. This form is for propagating a CHANGED dR into pTrel:
// if dR is moved to s * dR at fixed direction in (eta, phi), pass s * dR AND s * dEta. A weight w(dR) needs no formula,
// it goes on the fill of the exact pTrel.
#include "TMath.h"

inline double getPtRelFromDR(double muPt, double dR, double dEta, double jetEta)
{
  return muPt * dR * (1. + 0.5 * dEta * TMath::TanH(jetEta));
}
