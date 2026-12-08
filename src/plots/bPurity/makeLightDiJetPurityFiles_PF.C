// VARIANT purity files (2026-12-07, user: run it): the 7-bin nominal with the PbPb LIGHT template taken from the dijet
// sample only (nominal: dijet + BJet + MuJet shapes; see studyLightSampleChoice_PF.C). Surface fit redone in every
// window 60-300 GeV (value and fit error); 300-500 GeV takes the 200-300 GeV fit, as nominal. The RELATIVE purity
// systematics are BORROWED from the nominal (not remeasured), h_sysAbs_total / h_bPurity_sysAbs rebuilt. pp uses the
// dijet sample alone already, so its file is a link to the nominal. Check: the nominal sample choice must reproduce the
// nominal file in every window.
// Output: rootFiles/systematics/bPuritySys_{PFJets_PbPb,total_PFJets_pp}_csvV2_2D7binsLightDJ[_nIterOpt].root,
// read with BJET_PURITY_VARIANT=csvV2__2D7binsLightDJ BJET_NITER=opt. NOT nominal.
// Usage (from src/plots/bPurity/):  root -l -b -q -e '#define BJET_PT_7BINS 1' makeLightDiJetPurityFiles_PF.C
#include "../../systematics/systematics_simpleSurface_PF.C"
#include "fitPtRelCSVv2Cut_lowPt_PF.C"
#include "TKey.h"

void makeLightDiJetPurityFiles_PF(){
  using namespace ssurf;
  setvbuf(stdout, nullptr, _IOLBF, 0);
  setUniform(); nFit = nPR; gsMult = 1.175;
  setJetCollection("PFJets");
  fDAA = TFile::Open(Form("%s/%s", repo, dataPbPb));
  for(int s = 0; s < NS; s++) fS[s] = TFile::Open(Form("%s/%s", repo, Form(phFmt, sName[s])));
  if(!fDAA || !fS[0] || !fS[1] || !fS[2] || tvfEng){ printf("ERROR: inputs (or BJET_SS_ENGINE set)\n"); return; }
  auto &gs = pbc::gSamples;
  // "nom" here = all three samples for light, the nominal until 2026-12-07 (dijet only since)
  const std::vector<std::vector<int>> nom = {{0, 1, 2}, {0, 1, 2}, {0, 2}, {0, 1, 2}};
  gs = nom;
  const TString sd = TString::Format("%s/rootFiles/systematics/", repo), base = sd + "bPuritySys_PFJets_PbPb";
  TFile *fi = TFile::Open(base + "_csvV2_2D7bins.root"); if(!fi){ printf("ERROR: nominal file\n"); return; }
  TFile *fo = TFile::Open(base + "_csvV2_2D7binsLightDJ.root", "RECREATE");
  for(auto k : *fi->GetListOfKeys()){ if(TString(k->GetName()) == "info") continue; TObject *o = ((TKey*) k)->ReadObj(); fo->cd(); o->Write(k->GetName()); }
  const double e[12] = {60., 70., 80., 90., 100., 110., 120., 135., 150., 200., 300., 500.};
  double maxDiff = 0.;
  for(int c = 0; c < 4; c++){
    const TString sfx = Form("_C%d", c + 1);
    TH1D *p = (TH1D*) fi->Get("h_bPurity_nominal" + sfx), *rel = (TH1D*) fi->Get("h_sysRel_total" + sfx);
    TH1D *ab = (TH1D*) fi->Get("h_sysAbs_total" + sfx), *pa = (TH1D*) fi->Get("h_bPurity_sysAbs" + sfx);
    if(!p || !rel || !ab || !pa){ printf("ERROR: histograms %s\n", sfx.Data()); return; }
    double v = 0., ev = 0.;
    printf("C%d  nominal -> dijet-only light:", c + 1);
    for(int w = 0; w < 11; w++){
      const int i = p->FindBin(0.5*(e[w] + e[w + 1]));
      if(fabs(p->GetBinLowEdge(i) - e[w]) > 1e-6 || fabs(p->GetBinWidth(i) - (e[w + 1] - e[w])) > 1e-6){ printf("ERROR: binning at %g\n", e[w]); return; }
      const double old = p->GetBinContent(i);
      if(w < 10){
        static Win X; double nb = 0., nl = 0.;
        gs = nom; if(!plow::buildPb(fDAA, c, e[w], e[w + 1], X, nb, nl)) return;
        maxDiff = std::max(maxDiff, fabs(psimple(X).p - old));
        gs[3] = {0}; if(!plow::buildPb(fDAA, c, e[w], e[w + 1], X, nb, nl)) return;
        const Fit f = psimple(X); v = f.p; ev = f.e; gs = nom;
      }   // w = 10 (300-500 GeV): the 200-300 GeV fit
      const double a = rel->GetBinContent(i)*v;
      p->SetBinContent(i, v); p->SetBinError(i, ev); ab->SetBinContent(i, a); pa->SetBinContent(i, v); pa->SetBinError(i, a);
      printf(" %.3f>%.3f", old, v);
    }
    printf("\n");
    fo->cd(); p->Write(p->GetName(), TObject::kOverwrite); ab->Write(ab->GetName(), TObject::kOverwrite); pa->Write(pa->GetName(), TObject::kOverwrite);
  }
  printf("check: nominal sample choice vs nominal file, largest |difference| %.5f\n", maxDiff);
  fo->cd(); TNamed info("info", "VARIANT of the 7-bin nominal PF b purity: PbPb light template from the dijet sample only (2026-12-07), systematics borrowed. Not nominal."); info.Write();
  fo->Close(); fi->Close();
  const char *n[2] = {"bPuritySys_PFJets_PbPb", "bPuritySys_total_PFJets_pp"};
  gSystem->Exec(Form("cd %s && ln -sf %s_csvV2_2D7binsLightDJ.root %s_csvV2_2D7binsLightDJ_nIterOpt.root", sd.Data(), n[0], n[0]));
  gSystem->Exec(Form("cd %s && ln -sf %s_csvV2_2D7bins.root %s_csvV2_2D7binsLightDJ.root && ln -sf %s_csvV2_2D7bins.root %s_csvV2_2D7binsLightDJ_nIterOpt.root", sd.Data(), n[1], n[1], n[1], n[1]));
}
