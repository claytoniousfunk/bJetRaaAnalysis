// HEAVY-WEIGHT single jets in the PYTHIA+HYDJET DiJet LIGHT maps of the surface purity fit (NOMINAL since 2026-12-07,
// user: "apply option 1" of studyLightTemplateOutliers_PF.C). One simulated jet with a weight 100-200 x the rest carried
// up to half of the light template at CSVv2 ~ 1 in central classes.
// RULE: per coarse class and jet-pT bin of the map, a cell (ptRel x jet pT x CSVv2, one light flavor and 5% slice) is
// emptied when it holds fewer than 3 effective jets and its mean weight (err^2 / content) is above 30 x the median mean
// weight of the filled light cells of that class and jet-pT bin. The removed jets are also taken out of the allJets map,
// so the DiJet sample stays self-consistent (pseudo-data, jet-pT spectrum).
// Applied once, in memory, to the DiJet file's maps. BJET_PH_LIGHT_OUTLIERS=keep = no removal (before).
#pragma once
#include "TFile.h"
#include "TH3.h"
#include "TNamed.h"
#include "TString.h"
#include <vector>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>

namespace lightOutliers {
const double kMax = 30., maxNeff = 3.;
inline void apply(TFile *f){
  if(!f) return;
  const TString name = f->GetName();
  if(!name.Contains("PYTHIAHYDJET") || !name.Contains("_DiJet_")) return;
  const char *e = std::getenv("BJET_PH_LIGHT_OUTLIERS");
  if(e && TString(e) == "keep") return;
  if(f->GetList()->FindObject("lightOutliersApplied")) return;
  f->GetList()->Add(new TNamed("lightOutliersApplied", ""));
  const char *base = "h_muptrel_recoJetPt_csvV2_inclRecoMuonTag_triggerOn";
  const int slc[4][2] = {{1, 2}, {3, 6}, {7, 10}, {11, 16}};
  int nCell = 0; double removed = 0., total = 0.;
  for(int c = 0; c < 4; c++){
    std::vector<TH3*> h, all; std::vector<int> slice;
    for(int s = slc[c][0]; s <= slc[c][1]; s++){
      TH3 *a = nullptr; f->GetObject(Form("%s_allJets_C%d", base, s), a);
      for(const char *fl : {"uJets", "dJets", "sJets", "gJets"}){
        TH3 *x = nullptr; f->GetObject(Form("%s_%s_C%d", base, fl, s), x);
        if(x && a){ h.push_back(x); all.push_back(a); }
      }
    }
    if(h.empty()){ printf("WARNING lightOutliers: no light maps for class %d in %s\n", c, name.Data()); continue; }
    for(int iy = 0; iy <= h[0]->GetNbinsY() + 1; iy++){
      std::vector<double> w;
      for(TH3 *x : h) for(int ix = 1; ix <= x->GetNbinsX(); ix++) for(int iz = 0; iz <= x->GetNbinsZ() + 1; iz++){
        const double v = x->GetBinContent(ix, iy, iz), err = x->GetBinError(ix, iy, iz);
        if(v > 0. && err > 0.){ w.push_back(err*err/v); total += v; }
      }
      if(w.size() < 3) continue;
      std::nth_element(w.begin(), w.begin() + w.size()/2, w.end());
      const double med = w[w.size()/2];
      for(size_t m = 0; m < h.size(); m++) for(int ix = 1; ix <= h[m]->GetNbinsX(); ix++) for(int iz = 0; iz <= h[m]->GetNbinsZ() + 1; iz++){
        const double v = h[m]->GetBinContent(ix, iy, iz), err = h[m]->GetBinError(ix, iy, iz);
        if(!(v > 0. && err > 0.) || !(v*v/(err*err) < maxNeff && err*err/v > kMax*med)) continue;
        h[m]->SetBinContent(ix, iy, iz, 0.); h[m]->SetBinError(ix, iy, iz, 0.);
        const double va = all[m]->GetBinContent(ix, iy, iz), ea = all[m]->GetBinError(ix, iy, iz);
        all[m]->SetBinContent(ix, iy, iz, std::max(0., va - v)); all[m]->SetBinError(ix, iy, iz, std::sqrt(std::max(0., ea*ea - err*err)));
        nCell++; removed += v;
      }
    }
  }
  printf("light-template outliers: %d cells removed from the DiJet maps, %.1f%% of the light weight\n", nCell, total > 0. ? 100.*removed/total : 0.);
}
}
