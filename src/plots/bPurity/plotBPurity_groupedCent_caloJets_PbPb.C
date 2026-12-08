// PbPb calo-jet b purity in two grouped centrality classes, 0-30% (ultraFine
// slices 1-6) and 30-90% (slices 7-18), against the four coarse classes.
// Runs plotBPurity_caloJets_PbPb() with setCentScheme(kCent2Grouped) -- same
// data, templates, fit and configurations, only the slice sums change, so the
// templates are summed over the grouped class too -- and overlays the
// nominal-configuration purity (2 templates, g->bb share + 0.175) on the
// four-class result in rootFiles/bPurityResults/bPurity_caloJets_PbPb.root
// (run plotBPurity_caloJets_PbPb.C first if that file is stale).
//
// Outputs
//   figures/bPurity/caloJets_PbPb/grouped/          per-window fits and summaries, as the main macro
//   figures/bPurity/caloJets_PbPb/bPurity_vsJetPt_groupedCent.pdf
//   rootFiles/bPurityResults/bPurity_caloJets_PbPb_groupedCent.root
//
// Usage: root -l -b -q plotBPurity_groupedCent_caloJets_PbPb.C
// Run from: src/plots/bPurity/

#include "plotBPurity_caloJets_PbPb.C"

TString outRootGrouped;

// coll: jet collection ("" = BJET_JETCOLL env or caloJets)
void plotBPurity_groupedCent_caloJets_PbPb(bool rerun = true, const char *coll = "")
{
  setJetCollection(coll); setDefaultOutputs();
  static TString dir4 = outDir, dirG = Form("%s/grouped", outDir);
  static TString root4 = outRoot;
  outRootGrouped = Form("/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/bPurityResults/bPurity_%s_PbPb_groupedCent.root", collTag());
  if(rerun){
    setCentScheme(kCent2Grouped); outDir = dirG.Data(); outRoot = outRootGrouped.Data();
    plotBPurity_caloJets_PbPb();
    setCentScheme(kCent4); outDir = dir4.Data(); outRoot = root4.Data();
  }
  initPlotStyle();
  TFile *f4 = TFile::Open(root4), *fG = TFile::Open(outRootGrouped);
  if(!f4 || f4->IsZombie() || !fG || fG->IsZombie()){ printf("ERROR: cannot open the results files (%s, %s)\n", root4.Data(), outRootGrouped.Data()); return; }

  // grouped class g draws over the fine classes fine[g]
  const char *gTag[2] = {"C0to30", "C30to90"}, *gName[2] = {"0-30%", "30-90%"};
  const int fine[2][2] = {{0, 1}, {2, 3}};
  const char *fineTag[4] = {"C1", "C2", "C3", "C4"}, *fineName[4] = {"0-10%", "10-30%", "30-50%", "50-80%"};
  const char *fineHex[4] = {"#0072B2", "#009E73", "#0072B2", "#009E73"};
  const int fineMark[4] = {markFilledCircle, markFilledDiamond, markFilledCircle, markFilledDiamond};

  printf("\n%-8s %-18s | %-8s %-18s %-8s %-18s\n", "class", "grouped purity", "", "fine class a", "", "fine class b");
  for(int g = 0; g < 2; g++){
    TH1D *hg = nullptr, *ha = nullptr, *hb = nullptr;
    fG->GetObject(Form("h_bPurity_2tpl_GSplus0p175_%s", gTag[g]), hg);
    f4->GetObject(Form("h_bPurity_2tpl_GSplus0p175_%s", fineTag[fine[g][0]]), ha);
    f4->GetObject(Form("h_bPurity_2tpl_GSplus0p175_%s", fineTag[fine[g][1]]), hb);
    if(!hg || !ha || !hb){ printf("ERROR: missing purity histograms for %s\n", gName[g]); return; }
    for(int i = 1; i <= NPt; i++){
      if(hg->GetBinContent(i) <= 0.) continue;
      printf("%-8s %3.0f-%-5.0f %.3f +- %.3f | %-8s %.3f +- %.3f   %-8s %.3f +- %.3f%s\n", gName[g], ptEdges[i-1], ptEdges[i],
             hg->GetBinContent(i), hg->GetBinError(i), fineName[fine[g][0]], ha->GetBinContent(i), ha->GetBinError(i),
             fineName[fine[g][1]], hb->GetBinContent(i), hb->GetBinError(i), ptEdges[i-1] < ptReportMin - 1e-6 ? "  (underflow)" : "");
    }
  }

  std::vector<TObject*> keep;
  TCanvas *cv = new TCanvas("cGrouped", "", 1200, 500);
  cv->Divide(2, 1, 0.001, 0.001);
  const double ymax = 1.0;
  for(int g = 0; g < 2; g++){
    cv->cd(g+1); gPad->SetLeftMargin(0.14); gPad->SetBottomMargin(0.13); gPad->SetRightMargin(0.03); gPad->SetTopMargin(0.05);
    TH1F *fr = gPad->DrawFrame(ptEdges[0], 0., ptEdges[NPt], ymax);
    fr->GetXaxis()->SetTitle("#it{p}_{T}^{jet} [GeV]"); fr->GetYaxis()->SetTitle("b-jet purity (2 tpl, g#rightarrowb#bar{b} + 0.175)");
    fr->GetXaxis()->SetTitleSize(0.050); fr->GetYaxis()->SetTitleSize(0.050);
    fr->GetXaxis()->SetLabelSize(0.042); fr->GetYaxis()->SetLabelSize(0.042); fr->GetYaxis()->SetTitleOffset(1.3);
    drawUnderflowBand(0., ymax, 0.05*ymax);
    TH1D *hg = nullptr, *tg = nullptr, *nom = nullptr;
    fG->GetObject(Form("h_bPurity_2tpl_GSplus0p175_%s", gTag[g]), hg); fG->GetObject(Form("h_bPurity_truth_%s", gTag[g]), tg);
    hg = (TH1D*) hg->Clone(); tg = (TH1D*) tg->Clone(); nom = hg;
    for(int i = 1; i <= NPt; i++) tg->SetBinError(i, 0.);
    styleH(tg, "#000000", markOpenSquare, 1.2); tg->Draw("P same"); keep.push_back(tg);
    TLegend *leg = makeLegend(0.42, 0.62, 0.96, 0.84, 0.040);
    for(int k = 0; k < 2; k++){
      const int c = fine[g][k];
      TH1D *h = nullptr; f4->GetObject(Form("h_bPurity_2tpl_GSplus0p175_%s", fineTag[c]), h); h = (TH1D*) h->Clone();
      blankUnfitted(h, h);
      styleH(h, fineHex[c], fineMark[c], c % 2 ? 1.6 : 1.2); h->SetLineStyle(1);
      h->Draw("E1 same"); keep.push_back(h);
      leg->AddEntry(h, Form("%s, four classes", fineName[c]), "lp");
    }
    blankUnfitted(hg, nom);
    styleH(hg, "#D55E00", markFilledSquare, 1.3); hg->Draw("E1 same"); keep.push_back(hg);
    leg->AddEntry(hg, Form("%s, grouped", gName[g]), "lp");
    leg->AddEntry(tg, Form("%s PYTHIA+HYDJET truth", gName[g]), "p");
    leg->Draw(); keep.push_back(leg);
    TLatex la; la.SetNDC(); la.SetTextFont(42); la.SetTextSize(0.050);
    la.DrawLatex(0.19, 0.88, "PbPb 5.02 TeV, calo jets");
  }
  savePdfTight(cv, Form("%s/bPurity_vsJetPt_groupedCent.pdf", dir4.Data()));
  printf("figures written to %s and %s\n", dir4.Data(), dirG.Data());
}
