// b-jet R_Z (top) and the double ratio R_Z(b) / R_Z(incl) (bottom), per class, with the CSVv2 0.54 (loose)
// purities, against the nominal (2026-10-27, user: "hows the rz look", after combining the ptRel and IP3D
// tagged / untagged fits). Copy of plotBJetRZ_CSVv2WPs_PF.C with the double ratio added and these variants:
//   CSVv2 > 0.54, eps_b(MC)            P_tag f_pass / eps_b(MC)               chain suffix _csvV2loose
//   tagged + untagged ptRel fits        (f_b^tag N^tag + f_b^untag N^untag)/N  _csvV2looseTagUntagPtRel
//   ... ptRel < 150 GeV, IP3D above     the same, ln|IP3D| fits from 150 GeV   _csvV2looseTagUntag
// The last two use the b-tag efficiency measured in data by the same fits (no MC efficiency enters); the
// purity files are made by src/plots/bPurity/makeTagUntagPurityFiles_PF.C. The PbPb IP3D fits use pp PYTHIA
// templates (no PYTHIA+HYDJET IP3D scan yet).
// Exact rescaling, as plotBJetRZ_CSVv2WPs_PF.C: the purity multiplies the b spectrum and nothing else, so
//   X^variant = X^nominal x [b_PbPb(var) / b_PbPb(nom)] / [b_pp(var) / b_pp(nom)],  X = R_Z(b) or R_Z(b) / R_Z(incl)
// Errors: the nominal's statistical, with the b spectra's own statistical parts swapped for the variant's.
// Drawn: nominal with its total systematic (box) and normalisation (dashed box at 1); the variants with stat.
// Figure: figures/bPurity/PFJets_PbPb/csvV2/bJetRZ_doubleRatio_tagUntag_loose.pdf
// Usage, from src/calculateBJetsPerZ/:  root -l -b -q plotBJetRZ_CSVv2TagUntag_PF.C
//   (false): without the ln|IP3D| variant, figure suffixed _noIP3D
#include "TFile.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TLine.h"
#include "TBox.h"
#include "../../headers/plotting/plotStyle.h"
#include "../../headers/plotting/gridPads.h"

void plotBJetRZ_CSVv2TagUntag_PF(bool withIP3D = true){
  initPlotStyle();
  const TString repo = "/home/clayton/Analysis/code/bJetRaaAnalysis";
  const TString deck = repo + "/rootFiles/systematics/bJetsPerZSys_PF_MBcaloMatched_JEUppCorr_noFlatJEU_fakeGeoOnly_noRecoFloor_normSep_noStitch.root";
  const TString chainBase = repo + "/rootFiles/BJetPerZ_PFJets/bJetChain_PFJets_PbPb_dedicatedPurity";
  const int NV = 3; const char *vSfx[NV] = {"_csvV2loose", "_csvV2looseTagUntagPtRel", "_csvV2looseTagUntag"};
  const int nV = withIP3D ? NV : NV - 1;   // false: drop the ln|IP3D| variant (2026-10-29, user)
  const char *vLab[NV] = {"CSVv2 > 0.54, #varepsilon_{b} from MC", "tagged + untagged #it{p}_{T}^{rel} fits", "#it{p}_{T}^{rel} < 150 GeV, ln|IP_{3D}| above"};
  const int NC = 4; const char *cName[NC] = {"50-80%", "30-50%", "10-30%", "0-10%"}, *cTag[NC] = {"C4", "C3", "C2", "C1"};   // peripheral to central
  TFile *fD = TFile::Open(deck), *fN = TFile::Open(chainBase + ".root"), *fC[NV];
  if(!fD || !fN){ printf("ERROR: inputs\n"); return; }
  for(int v = 0; v < nV; v++){ fC[v] = TFile::Open(chainBase + vSfx[v] + ".root"); if(!fC[v]){ printf("ERROR: chain output %s\n", vSfx[v]); return; } }
  TH1 *ppN = (TH1*) fN->Get("bJetsPerZ_pp"), *ppC[NV];
  for(int v = 0; v < nV; v++) ppC[v] = (TH1*) fC[v]->Get("bJetsPerZ_pp");

  const int NW = 4; const double edges[NW+1] = {80., 100., 120., 150., 200.};   // the reported range
  auto relE = [](TH1 *h, int i){ return h->GetBinContent(i) > 0. ? h->GetBinError(i)/h->GetBinContent(i) : 0.; };
  const int NR = 2; const char *rowBase[NR] = {"b_PbPbOverPP", "bOverIncl_PbPbOverPP"}, *rowName[NR] = {"R_Z(b)", "R_Z(b) / R_Z(incl)"};
  TH1D *hN[NR][NC], *hNs[NR][NC], *hV[NR][NC][NV]; double normRel[NR][NC];
  for(int row = 0; row < NR; row++){
    printf("\n%s, 80-100 100-120 120-150 150-200 GeV (stat.; nominal also total syst.)\n", rowName[row]);
    for(int c = 0; c < NC; c++){
      auto bk = [&](const char *n){ TH1D *h = new TH1D(Form("%s_%d_%d", n, row, c), "", NW, edges); h->SetDirectory(nullptr); return h; };
      hN[row][c] = bk("nom"); hNs[row][c] = bk("nomSys");
      TH1 *r = (TH1*) fD->Get(Form("h_nom_%s_%s", rowBase[row], cTag[c])), *rs = (TH1*) fD->Get(Form("h_statRel_%s_%s", rowBase[row], cTag[c]));
      TH1 *ry = (TH1*) fD->Get(Form("h_sysRel_total_%s_%s", rowBase[row], cTag[c])), *rn = (TH1*) fD->Get(Form("h_normRel_total_%s_%s", rowBase[row], cTag[c]));
      TH1 *bN = (TH1*) fN->Get(Form("bJetsPerZ_%s", cTag[c]));
      if(!r || !rs || !ry || !rn || !bN){ printf("ERROR: %s %s histograms\n", rowBase[row], cTag[c]); return; }
      normRel[row][c] = rn->GetBinContent(rn->FindBin(90.));
      printf("  %s\n    nominal          ", cName[c]);
      for(int w = 0; w < NW; w++){
        const double x = 0.5*(edges[w] + edges[w+1]); const int i = r->FindBin(x); const double val = r->GetBinContent(i);
        hN[row][c]->SetBinContent(w + 1, val); hN[row][c]->SetBinError(w + 1, val*rs->GetBinContent(i));
        hNs[row][c]->SetBinContent(w + 1, val); hNs[row][c]->SetBinError(w + 1, val*ry->GetBinContent(i));
        printf("  %.3f +- %.3f +- %.3f", val, val*rs->GetBinContent(i), val*ry->GetBinContent(i));
      }
      printf("\n");
      for(int v = 0; v < nV; v++){
        hV[row][c][v] = bk(Form("var%d", v));
        TH1 *bC = (TH1*) fC[v]->Get(Form("bJetsPerZ_%s", cTag[c]));
        printf("    %-16s ", vSfx[v] + 6);
        for(int w = 0; w < NW; w++){
          const double x = 0.5*(edges[w] + edges[w+1]); const int i = r->FindBin(x), ib = bN->FindBin(x);
          const double k = (bC->GetBinContent(ib)/bN->GetBinContent(ib))/(ppC[v]->GetBinContent(ib)/ppN->GetBinContent(ib));
          const double s0 = rs->GetBinContent(i);
          const double s2 = s0*s0 - pow(relE(bN, ib), 2) - pow(relE(ppN, ib), 2) + pow(relE(bC, ib), 2) + pow(relE(ppC[v], ib), 2);
          const double val = hN[row][c]->GetBinContent(w + 1)*k;
          hV[row][c][v]->SetBinContent(w + 1, val); hV[row][c][v]->SetBinError(w + 1, val*sqrt(TMath::Max(s0*s0, s2)));
          printf("  %.3f +- %.3f (x%.2f)", val, hV[row][c][v]->GetBinError(w + 1), k);
        }
        printf("\n");
      }
    }
  }

  TCanvas *cv = new TCanvas("cv", "", 2000, 1400);
  const double lm = 0.07, rm = 0.01, bm = 0.15, tm = 0.06;
  GridPads g = makeGridPads(cv, NC, NR, lm, rm, bm, tm);
  const char *hexV[NV] = {okabeHex[1], okabeHex[2], okabeHex[5]};
  const int markV[NV] = {markOpenSquare, markFilledDiamond, markFilledSquare};
  const double yMax[NR] = {1.2, 2.4};
  TLegend *lg = nullptr;
  for(int row = 0; row < NR; row++) for(int c = 0; c < NC; c++){
    g.at(c, row)->cd();
    TH1F *fr = gPad->DrawFrame(80., 0., 200., yMax[row]); g.styleFrame(fr, c, row, 0.055);
    fr->GetXaxis()->SetLabelSize(g.bottom(row) ? 0.06 : 0.); fr->GetYaxis()->SetLabelSize(g.left(c) ? 0.06 : 0.);
    if(row == 0) fr->GetYaxis()->ChangeLabel(1, -1, 0.);
    TLine *u = new TLine(80., 1., 200., 1.); u->SetLineStyle(2); u->SetLineWidth(2); u->Draw();
    TBox *nb = new TBox(82., 1. - normRel[row][c], 87., 1. + normRel[row][c]); nb->SetFillStyle(0); nb->SetLineStyle(2); nb->SetLineWidth(2); nb->SetLineColor(kGray + 2); nb->Draw("l");
    hNs[row][c]->SetFillColorAlpha(kGray + 1, 0.45); hNs[row][c]->SetLineWidth(0); hNs[row][c]->SetMarkerSize(0); hNs[row][c]->Draw("E2 SAME");
    styleH(hN[row][c], hexData, markFilledCircle, 2.4); hN[row][c]->SetLineWidth(3); hN[row][c]->Draw("E1 X0 SAME");
    for(int v = 0; v < nV; v++){ styleH(hV[row][c][v], hexV[v], markV[v], v == 1 ? 2.8 : 2.2); hV[row][c][v]->SetLineWidth(3); hV[row][c][v]->Draw("E1 X0 SAME"); }
    gPad->RedrawAxis();
    if(row == 0) g.text(c, row, 0.09, cName[c], 0.065, 62);
    if(row == 0 && c == 0){
      cv->cd(); lg = makeLegend(0.07, 0.0, 0.99, 0.07, 0.024); lg->SetNColumns(4);
      lg->AddEntry(hN[row][c], "nominal (syst.)", "pe");
      for(int v = 0; v < nV; v++) lg->AddEntry(hV[row][c][v], vLab[v], "pe");
    }
  }
  cv->cd(); lg->Draw();
  TLatex a; a.SetNDC(); a.SetTextFont(42); a.SetTextSize(0.032);
  a.SetTextAlign(31); a.DrawLatex(1. - rm, 0.085, "#it{p}_{T}^{jet} (GeV)");
  const double ih = (1. - bm - tm)/NR;
  a.SetTextAngle(90); a.SetTextAlign(23);
  a.DrawLatex(0.018, bm + 1.5*ih, "#it{R}_{Z}^{b}"); a.DrawLatex(0.018, bm + 0.5*ih, "#it{R}_{Z}^{b} / #it{R}_{Z}^{incl}");
  g.cmsLabel(cv, "Internal", "PbPb / pp (5.02 TeV),  b purity with CSVv2 0.54", 1.2);
  const TString out = repo + "/figures/bPurity/PFJets_PbPb/csvV2/bJetRZ_doubleRatio_tagUntag_loose" + (withIP3D ? "" : "_noIP3D") + ".pdf";
  savePdfTight(cv, out);
  printf("\nfigure %s\n", out.Data());
}
