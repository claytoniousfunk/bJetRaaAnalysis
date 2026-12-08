// b-jet R_Z (PbPb / pp b jets per Z), nominal vs a variant of the chain, PF
// MBcaloMatched, reverse unfolding (2026-10-09). Reads two files with the
// bJetsPerZSys_PF_* layout (h_nom_b_PbPbOverPP_C<c>, h_statRel_*, h_sysRel_total_*)
// and draws, per class, both with stat. bars and the nominal's systematic band,
// plus variant / nominal underneath.
// First use: the 3-template fit with the g->bb share free (h_bPurity_3tpl_freeGS) in
// place of the nominal 2-template purity, pp and PbPb, the chain rerun with it.
// Usage, from src/calculateBJetsPerZ/:
//   root -l -b -q 'plotBJetRZ_compareVariants_PF.C("reverseUnfold_freeGS","g#rightarrowb#bar{b} share free (3 templates)")'
#include "TFile.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TLatex.h"
#include "TBox.h"
#include "../../headers/plotting/plotStyle.h"
#include "../../headers/plotting/ratioPanel.h"

void plotBJetRZ_compareVariants_PF(const char *variant = "reverseUnfold_freeGS", const char *varLabel = "variant", const char *nomTag = "reverseUnfold"){
  initPlotStyle();
  const char *base = "/home/clayton/Analysis/code/bJetRaaAnalysis";
  TFile *fN = TFile::Open(Form("%s/rootFiles/systematics/bJetsPerZSys_PF_MBcaloMatched_JEUppCorr_%s.root", base, nomTag));
  TFile *fV = TFile::Open(Form("%s/rootFiles/systematics/bJetsPerZSys_PF_MBcaloMatched_JEUppCorr_%s.root", base, variant));
  if(!fN || !fV){ printf("ERROR: inputs\n"); return; }
  const char *lab[4] = {"0-10%", "10-30%", "30-50%", "50-80%"};
  const double xLo = 80., xHi = 300.;
  TCanvas *cv = new TCanvas("cvv", "", 4*380, 560); cv->Divide(4, 1, 0.001, 0.001);
  printf("b-jet R_Z: nominal (%s) -> %s\n", nomTag, variant);
  for(int c = 1; c <= 4; c++){
    TH1D *n = (TH1D*) fN->Get(Form("h_nom_b_PbPbOverPP_C%d", c)), *v = (TH1D*) fV->Get(Form("h_nom_b_PbPbOverPP_C%d", c));
    TH1D *sn = (TH1D*) fN->Get(Form("h_statRel_b_PbPbOverPP_C%d", c)), *sv = (TH1D*) fV->Get(Form("h_statRel_b_PbPbOverPP_C%d", c));
    TH1D *yn = (TH1D*) fN->Get(Form("h_sysRel_total_b_PbPbOverPP_C%d", c));
    if(!n || !v || !sn || !sv || !yn){ printf("ERROR: C%d histograms missing\n", c); return; }
    TH1D *hn = (TH1D*) n->Clone(Form("hn%d", c)), *hv = (TH1D*) v->Clone(Form("hv%d", c)); hn->SetDirectory(nullptr); hv->SetDirectory(nullptr);
    printf("  %s:", lab[c-1]);
    for(int i = 1; i <= hn->GetNbinsX(); i++){
      const double lo = hn->GetBinLowEdge(i), hi = lo + hn->GetBinWidth(i);
      if(lo < xLo - 1e-6 || hi > xHi + 1e-6 || hn->GetBinContent(i) <= 0){ hn->SetBinContent(i, -9); hv->SetBinContent(i, -9); hn->SetBinError(i, 0); hv->SetBinError(i, 0); continue; }
      hn->SetBinError(i, hn->GetBinContent(i)*sn->GetBinContent(i)); hv->SetBinError(i, hv->GetBinContent(i)*sv->GetBinContent(i));
      printf("  %3.0f-%3.0f %.3f -> %.3f (%.2f)", lo, hi, n->GetBinContent(i), v->GetBinContent(i), v->GetBinContent(i)/n->GetBinContent(i));
    }
    printf("\n");
    cv->cd(c); TPad *top, *bot; splitPads(top, bot, 0.30, 0.18); top->cd();
    TH1F *fr = top->DrawFrame(xLo, 0., xHi, 1.6); fr->GetYaxis()->SetTitle("#it{b}-jet #it{R}_{Z} (PbPb / pp per #it{N}_{Z})"); fr->GetXaxis()->SetLabelSize(0); fr->GetYaxis()->SetTitleSize(0.055); fr->GetYaxis()->SetTitleOffset(1.4);
    TLine *one = new TLine(xLo, 1, xHi, 1); one->SetLineStyle(7); one->SetLineColor(kGray+2); one->Draw();
    for(int i = 1; i <= hn->GetNbinsX(); i++){ if(hn->GetBinContent(i) <= 0) continue; const double y = hn->GetBinContent(i), e = y*yn->GetBinContent(i);
      TBox *bx = new TBox(hn->GetBinLowEdge(i), y - e, hn->GetBinLowEdge(i) + hn->GetBinWidth(i), y + e); bx->SetFillColorAlpha(TColor::GetColor(hexData), 0.15); bx->SetLineWidth(0); bx->Draw(); }
    styleH(hn, hexData, markFilledCircle, 1.1); styleH(hv, okabeHex[6], markOpenSquare, 1.2);
    hn->Draw("E1 X0 same"); hv->Draw("E1 X0 same");
    TLatex la; la.SetNDC(); la.SetTextFont(42); la.SetTextSize(0.06); la.DrawLatex(0.22, 0.86, lab[c-1]);
    if(c == 1){ TLegend *lg = makeLegend(0.22, 0.62, 0.95, 0.80, 0.045); lg->AddEntry(hn, "nominal (stat., sys. band)", "pe"); lg->AddEntry(hv, varLabel, "pe"); lg->Draw(); }
    bot->cd(); TH1D *r = makeRatio(hv, hn, Form("r%d", c)); TH1F *fb = bot->DrawFrame(xLo, 0.5, xHi, 1.5); styleRatioAxes((TH1D*) fb, "#it{p}_{T}^{jet} [GeV]", "variant / nom.");
    unityLine(xLo, xHi)->Draw(); styleH(r, okabeHex[6], markOpenSquare, 1.2); r->Draw("E1 X0 same");
  }
  savePdfTight(cv, Form("%s/figures/fullChain_PF_MBcaloMatched/12_reverseUnfold/bJetRZ_%s_vs_%s.pdf", base, variant, nomTag));
}
