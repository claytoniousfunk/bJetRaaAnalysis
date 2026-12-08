// PbPb calo-jet b purity with the two light-template sources of
// caloJetBPurityFit_PbPb.h, side by side:
//   kLightSmearedPP  pp PYTHIA light, jet axis smeared to the sigma fitted on
//                    PYTHIA+HYDJET b and c in each class and window (nominal)
//   kLightPH         PYTHIA+HYDJET light (u+d+s+g) from the class and window
//                    itself, DiJet + BJet + MuJet weighted by effective entries
// Runs plotBPurity_caloJets_PbPb() once per source (rerun = false reuses the
// results files), then overlays the nominal-configuration purities
// (2 templates, g->bb share + 0.175) and the fits' chi2/ndf.
//
// Outputs
//   figures/bPurity/caloJets_PbPb/            nominal (smeared pp light), as plotBPurity_caloJets_PbPb.C
//   figures/bPurity/caloJets_PbPb/lightPH/    the same with the PYTHIA+HYDJET light
//   figures/bPurity/caloJets_PbPb/bPurity_vsJetPt_lightSource.pdf
//   figures/bPurity/caloJets_PbPb/chi2_vsJetPt_lightSource.pdf
//   rootFiles/bPurityResults/bPurity_caloJets_PbPb_lightPH.root
//
// Usage: root -l -b -q plotBPurity_lightSourceCompare_caloJets_PbPb.C
// Run from: src/plots/bPurity/

#include "plotBPurity_caloJets_PbPb.C"

TString outRootPH;

// coll: jet collection ("" = BJET_JETCOLL env or caloJets). Only meaningful for
// caloJets: caloMatchedPF has no smeared-pp light.
void plotBPurity_lightSourceCompare_caloJets_PbPb(bool rerun = true, const char *coll = "")
{
  setJetCollection(coll); setDefaultOutputs();
  static TString dirPP = outDir, dirPH = Form("%s/lightPH", outDir);
  static TString rootPP = outRoot;
  outRootPH = Form("/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/bPurityResults/bPurity_%s_PbPb_lightPH.root", collTag());
  if(rerun){
    lightSource = kLightSmearedPP; outDir = dirPP.Data(); outRoot = rootPP.Data();
    printf("\n######## light template: smeared pp (nominal) ########\n");
    plotBPurity_caloJets_PbPb();
    lightSource = kLightPH; outDir = dirPH.Data(); outRoot = outRootPH.Data();
    printf("\n######## light template: PYTHIA+HYDJET ########\n");
    plotBPurity_caloJets_PbPb();
    lightSource = kLightSmearedPP; outDir = dirPP.Data(); outRoot = rootPP.Data();
  }
  initPlotStyle();
  TFile *fPP = TFile::Open(rootPP), *fPH = TFile::Open(outRootPH);
  if(!fPP || fPP->IsZombie() || !fPH || fPH->IsZombie()){ printf("ERROR: cannot open the results files\n"); return; }
  (void) fPH;

  printf("\n%-8s %-9s %-18s %-18s %-7s | %-6s %-6s\n", "class", "jet pT", "smeared-pp light", "PH light", "diff", "chi2pp", "chi2PH");
  for(int c = 0; c < nCls; c++){
    TH1D *a = nullptr, *b = nullptr, *ca = nullptr, *cb = nullptr;
    fPP->GetObject(Form("h_bPurity_2tpl_GSplus0p175_%s", clsTag[c]), a); fPH->GetObject(Form("h_bPurity_2tpl_GSplus0p175_%s", clsTag[c]), b);
    fPP->GetObject(Form("h_chi2ndf_2tpl_GSplus0p175_%s", clsTag[c]), ca); fPH->GetObject(Form("h_chi2ndf_2tpl_GSplus0p175_%s", clsTag[c]), cb);
    if(!a || !b || !ca || !cb){ printf("ERROR: missing histograms for %s\n", clsTag[c]); return; }
    for(int i = 1; i <= NPt; i++){
      if(a->GetBinContent(i) <= 0.) continue;
      printf("%-8s %3.0f-%-5.0f %.3f +- %.3f     %.3f +- %.3f     %+.3f  | %5.2f  %5.2f%s\n", clsName[c], ptEdges[i-1], ptEdges[i],
             a->GetBinContent(i), a->GetBinError(i), b->GetBinContent(i), b->GetBinError(i), b->GetBinContent(i) - a->GetBinContent(i),
             ca->GetBinContent(i), cb->GetBinContent(i), ptEdges[i-1] < ptReportMin - 1e-6 ? "  (underflow)" : "");
    }
  }

  std::vector<TObject*> keep;
  auto panels = [&](const char *name, double ymax, const char *ytitle, const char *hName, bool withTruth, bool unityLineAt1){
    TCanvas *cv = new TCanvas(name, "", 1200, 1000);
    cv->Divide(2, 2, 0.001, 0.001);
    for(int c = 0; c < nCls; c++){
      cv->cd(c+1); gPad->SetLeftMargin(0.14); gPad->SetBottomMargin(0.13); gPad->SetRightMargin(0.03); gPad->SetTopMargin(0.05);
      TH1F *fr = gPad->DrawFrame(ptEdges[0], 0., ptEdges[NPt], ymax);
      fr->GetXaxis()->SetTitle("#it{p}_{T}^{jet} [GeV]"); fr->GetYaxis()->SetTitle(ytitle);
      fr->GetXaxis()->SetTitleSize(0.050); fr->GetYaxis()->SetTitleSize(0.050);
      fr->GetXaxis()->SetLabelSize(0.042); fr->GetYaxis()->SetLabelSize(0.042); fr->GetYaxis()->SetTitleOffset(1.3);
      drawUnderflowBand(0., ymax, 0.05*ymax);
      if(unityLineAt1){ TLine *l = unityLine(ptEdges[0], ptEdges[NPt]); l->Draw(); keep.push_back(l); }
      TH1D *a = nullptr, *b = nullptr, *t = nullptr, *nom = nullptr;
      fPP->GetObject(Form("%s_%s", hName, clsTag[c]), a); fPH->GetObject(Form("%s_%s", hName, clsTag[c]), b);
      fPP->GetObject(Form("h_bPurity_2tpl_GSplus0p175_%s", clsTag[c]), nom);
      a = (TH1D*) a->Clone(); b = (TH1D*) b->Clone();
      blankUnfitted(a, nom); blankUnfitted(b, nom);
      styleH(a, "#0072B2", markFilledCircle, 1.2); styleH(b, "#D55E00", markFilledSquare, 1.2);
      if(withTruth){
        fPP->GetObject(Form("h_bPurity_truth_%s", clsTag[c]), t); t = (TH1D*) t->Clone();
        for(int i = 1; i <= NPt; i++) t->SetBinError(i, 0.);
        styleH(t, "#000000", markOpenCircle, 1.2); t->Draw("P same"); keep.push_back(t);
      }
      a->Draw("E1 same"); b->Draw("E1 same");
      keep.push_back(a); keep.push_back(b);
      TLatex la; la.SetNDC(); la.SetTextFont(42); la.SetTextSize(0.050);
      la.DrawLatex(0.19, 0.88, Form("PbPb %s, calo jets", clsName[c]));
      if(c == 0){
        TLegend *leg = makeLegend(0.47, withTruth ? 0.64 : 0.70, 0.96, 0.84, 0.040);
        leg->AddEntry(a, "smeared pp light (nominal)", "lp");
        leg->AddEntry(b, "PYTHIA+HYDJET light", "lp");
        if(withTruth) leg->AddEntry(t, "PYTHIA+HYDJET truth", "p");
        leg->Draw(); keep.push_back(leg);
      }
    }
    return cv;
  };
  savePdfTight(panels("cPur", 1.0, "b-jet purity (2 tpl, g#rightarrowb#bar{b} + 0.175)", "h_bPurity_2tpl_GSplus0p175", true, false),
               Form("%s/bPurity_vsJetPt_lightSource.pdf", dirPP.Data()));
  savePdfTight(panels("cChi", 3.0, "#chi^{2}/ndf of the nominal fit", "h_chi2ndf_2tpl_GSplus0p175", false, true),
               Form("%s/chi2_vsJetPt_lightSource.pdf", dirPP.Data()));
  printf("figures written to %s\n", dirPP.Data());
}
