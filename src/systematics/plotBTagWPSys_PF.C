// b-tag working-point systematic, extraction figure (2026-11-05). The whole b-jet chain is
// run with the CSVv2 MEDIUM (0.84) purity instead of the nominal LOOSE (0.54); the source is
// the signed medium / loose - 1 of the b jets per Z, correlated between pp and PbPb
// (bJetsPerZSys_PF_PbPb.C, altWPChainTag). Top row: b jets per Z, medium / loose, pp and the
// four PbPb classes (pp, 50-80 ... 0-10%). Bottom row: the source on R_Z(b) -- bin by bin,
// |(1 + d_PbPb)/(1 + d_pp) - 1|, and as assigned (since 2026-11-05 flat in pT: the mean of the
// bin-by-bin values over 80-200 GeV, bWPMeanLo / bWPMeanHi in bJetsPerZSys_PF_PbPb.C).
//
// Inputs: the two chain files bJetChain_PFJets_PbPb_dedicatedPurity_csvV2{loose,medium}.root
// (bJetsPerZ_<sys>) and the raw b-jet systematics file (h_sysRel_bTagWP_b_PbPbOverPP_C<i>).
// Usage, from src/systematics/:  root -l -b -q plotBTagWPSys_PF.C
// Writes figures/systematics/bTagWP/bTagWPSys_PF.pdf

#include "TFile.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TLine.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TSystem.h"
#include "../../headers/plotting/plotStyle.h"
#include "../../headers/plotting/gridPads.h"

void plotBTagWPSys_PF(const char *fNom = "../../rootFiles/BJetPerZ_PFJets/bJetChain_PFJets_PbPb_dedicatedPurity_csvV2loose.root",
                      const char *fAlt = "../../rootFiles/BJetPerZ_PFJets/bJetChain_PFJets_PbPb_dedicatedPurity_csvV2medium.root",
                      const char *fSys = "../../rootFiles/systematics/bJetsPerZSys_PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly_csvV2loose.root")
{
  initPlotStyle();
  TFile *fn = TFile::Open(fNom), *fa = TFile::Open(fAlt), *fs = TFile::Open(fSys);
  if(!fn || !fa || !fs || fn->IsZombie() || fa->IsZombie() || fs->IsZombie()){ printf("ERROR: input missing\n"); return; }
  const char *sys[5] = {"pp", "C4", "C3", "C2", "C1"};
  const char *lab[5] = {"pp", "PbPb 50-80%", "PbPb 30-50%", "PbPb 10-30%", "PbPb 0-10%"};
  const double xLo = 80., xHi = 200.;

  TH1D *r[5];
  for(int k = 0; k < 5; k++){
    TH1D *n = nullptr, *a = nullptr; fn->GetObject(Form("bJetsPerZ_%s", sys[k]), n); fa->GetObject(Form("bJetsPerZ_%s", sys[k]), a);
    if(!n || !a){ printf("ERROR: bJetsPerZ_%s missing\n", sys[k]); return; }
    r[k] = (TH1D*) a->Clone(Form("r%d", k)); r[k]->SetDirectory(nullptr); r[k]->Divide(n);
    for(int b = 1; b <= r[k]->GetNbinsX(); b++){ r[k]->SetBinError(b, 0.); const double lo = r[k]->GetBinLowEdge(b); if(lo < xLo - 1e-6 || lo >= xHi - 1e-6) r[k]->SetBinContent(b, -1.); }
  }

  printf("b-tag working point: medium / loose - 1 (%%) of b jets per Z, and on R_Z(b): bin by bin | assigned\n");
  TCanvas *c = new TCanvas("cWP", "", 2000, 1000);
  GridPads g = makeGridPads(c, 5, 2, 0.07, 0.012, 0.11, 0.07);
  TH1D *lgB = nullptr, *lgA = nullptr;
  for(int ix = 0; ix < 5; ix++){
    g.at(ix, 0)->cd();
    TH1F *fr = gPad->DrawFrame(xLo, 0.50, xHi, 1.50); g.styleFrame(fr, ix, 0, 0.070); fr->GetXaxis()->SetNdivisions(505);
    TLine *one = new TLine(xLo, 1., xHi, 1.); one->SetLineStyle(2); one->SetLineWidth(2); one->SetLineColor(kGray + 2); one->Draw();
    styleH(r[ix], hexData, markFilledCircle, 2.0); r[ix]->SetLineWidth(3); r[ix]->Draw("P X0 same");
    g.text(ix, 0, 0.10, lab[ix], 0.070);
    printf("  %-12s spectrum:", lab[ix]);
    for(int b = 1; b <= r[ix]->GetNbinsX(); b++) if(r[ix]->GetBinContent(b) > 0.) printf(" %.0f-%.0f:%+.1f", r[ix]->GetBinLowEdge(b), r[ix]->GetXaxis()->GetBinUpEdge(b), 100.*(r[ix]->GetBinContent(b) - 1.));
    gPad->RedrawAxis();

    g.at(ix, 1)->cd();
    TH1F *f2 = gPad->DrawFrame(xLo, 0., xHi, 0.45); g.styleFrame(f2, ix, 1, 0.070); f2->GetXaxis()->SetNdivisions(505);
    if(ix == 0){ printf("\n"); g.text(ix, 1, 0.12, "(pp enters each class,", 0.055); g.text(ix, 1, 0.21, "correlated)", 0.055); gPad->RedrawAxis(); continue; }
    TH1D *bb = (TH1D*) r[ix]->Clone(Form("bb%d", ix)); bb->Reset();
    for(int b = 1; b <= bb->GetNbinsX(); b++){ if(r[ix]->GetBinContent(b) <= 0.) continue;
      const int bp = r[0]->FindBin(bb->GetBinCenter(b)); bb->SetBinContent(b, fabs(r[ix]->GetBinContent(b)/r[0]->GetBinContent(bp) - 1.)); }
    TH1D *as = nullptr; fs->GetObject(Form("h_sysRel_bTagWP_b_PbPbOverPP_%s", sys[ix]), as);
    if(!as){ printf("ERROR: assigned bTagWP source missing for %s\n", lab[ix]); return; }
    as = (TH1D*) as->Clone(Form("as%d", ix)); as->SetDirectory(nullptr);
    for(int b = 1; b <= as->GetNbinsX(); b++){ const double lo = as->GetBinLowEdge(b); if(lo < xLo - 1e-6 || lo >= xHi - 1e-6) as->SetBinContent(b, 0.); as->SetBinError(b, 0.); }
    styleH(bb, hexData, markFilledCircle, 2.0); bb->SetLineWidth(3); bb->Draw("P X0 same");
    as->SetLineColor(TColor::GetColor(okabeHex[5])); as->SetLineWidth(4); as->SetMarkerSize(0); as->Draw("HIST same");
    if(ix == 1){ lgB = bb; lgA = as; }
    printf("  | R_Z bin by bin:");
    for(int b = 1; b <= bb->GetNbinsX(); b++) if(r[ix]->GetBinContent(b) > 0.) printf(" %.1f", 100.*bb->GetBinContent(b));
    printf("  | assigned:");
    for(int b = 1; b <= as->GetNbinsX(); b++) if(as->GetBinContent(b) > 0.) printf(" %.1f", 100.*as->GetBinContent(b));
    printf("\n");
    gPad->RedrawAxis();
  }
  g.at(1, 1)->cd();
  TLegend *l2 = makeLegend(0.08, 0.60, 0.97, 0.84, 0.060*g.sizeScale());
  l2->AddEntry(lgB, "bin by bin", "p"); l2->AddEntry(lgA, "assigned (mean, 80-200 GeV)", "l"); l2->Draw();
  c->cd();
  TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.034); t.SetTextAlign(21);
  t.DrawLatex(0.07 + (1. - 0.07 - 0.012)/2., 0.015, "#it{b}-jet #it{p}_{T} (GeV)");
  t.SetTextAngle(90);
  t.DrawLatex(0.022, 0.11 + 0.82*0.75, "#it{b} jets per #it{Z}, medium / loose");
  t.DrawLatex(0.022, 0.11 + 0.82*0.25, "Working point on #it{R}_{Z}^{b}");
  g.cmsLabel(c, "Internal", "CSVv2 > 0.84 vs > 0.54,  #sqrt{#it{s}_{NN}} = 5.02 TeV", 1.2);
  gSystem->mkdir("../../figures/systematics/bTagWP", kTRUE);
  savePdfTight(c, "../../figures/systematics/bTagWP/bTagWPSys_PF.pdf");
}
