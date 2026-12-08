// Copy of plotPtRelCSVv2Cut_exampleFit_PF.C (2026-11-09, for the HIN-23-008 paper draft) that also
// draws a pp cell: cls = -1 is pp (buildPP of fitPtRelCSVv2Cut_lowPt_PF.C, the pp row of the grid,
// tagged category), 0..3 the PbPb classes as in the original (0 = 0-10%). Same fits as the grid, so
// P_tag and the deviance match its cells; PbPb data after the uncorrelated muon-jet subtraction.
// Figure: figures/bPurity/PFJets_PbPb/csvV2/exampleFit_<pp|cls tag>_<lo>to<hi>_wp<cut>_fit<max>.pdf
// Usage, from src/plots/bPurity/:  root -l -b -q 'plotPtRelCSVv2Cut_exampleFit_withPP_PF.C(-1, 80., 100., 0.54, 5.0)'
#include "plotPtRelCSVv2Cut_fitGrid_PF.C"

void plotPtRelCSVv2Cut_exampleFit_withPP_PF(int cls = 0, double lo = 80., double hi = 100., double wp = 0.54, double fitMax = 5.0){
  using namespace fgrid; using namespace plow; using namespace pcut;
  nFit = (int)(fitMax/ptRelBW + 0.5);
  setCats(Form("cut%.2f", wp));
  setJetCollection("PFJets"); initPlotStyle();
  const Model &M1 = models[0];
  const bool isPP = cls < 0;
  Win X;
  if(isPP){
    TFile *fD = TFile::Open(Form("%s/%s", repo, dataName)), *fM = TFile::Open(Form("%s/%s", repo, mcName));
    if(!fD || !fM || fD->IsZombie() || fM->IsZombie()){ printf("ERROR: pp inputs\n"); return; }
    if(!buildPP(fD, fM, lo, hi, X)) return;
  } else {
    TFile *fD = TFile::Open(Form("%s/%s", repo, dataPbPb));
    for(int s = 0; s < NS; s++) fS[s] = TFile::Open(Form("%s/%s", repo, Form(phFmt, sName[s])));
    if(!fD || !fS[0] || !fS[1] || !fS[2]){ printf("ERROR: PbPb inputs\n"); return; }
    double nEffB = 0., nEffL = 0.; if(!buildPb(fD, cls, lo, hi, X, nEffB, nEffL)) return;
  }
  Win P = catWin(X, 1); Result rT = fitWin(M1, P, P.d);
  Cell C = makeCell(M1, P, rT, "example");
  printf("%s %.0f-%.0f GeV: P_tag %.3f +- %.3f, deviance / ndf %.1f / %d, %.0f tagged jets\n", isPP ? "pp" : cName[cls], lo, hi, C.pur, C.epur, C.dev, C.ndf, C.nTag);

  // the grid draws the fraction per 0.5 GeV; here per GeV, so the axis reads (1/N_tag) dN_tag/dptRel
  C.d->Scale(1., "width"); C.t->Scale(1., "width"); for(int F = 0; F < NF; F++) C.c[F]->Scale(1., "width");
  const int colF[NF] = {TColor::GetColor(okabeHex[1]), TColor::GetColor(okabeHex[5]), TColor::GetColor(okabeHex[2])};   // as the grid
  TCanvas *cv = new TCanvas("cvEx", "", 1100, 800);
  const double yS = 0.36;
  TPad *pt = new TPad("pt", "", 0., yS, 1., 1.), *pb = new TPad("pb", "", 0., 0., 1., yS);
  pt->SetLeftMargin(0.17); pt->SetRightMargin(0.04); pt->SetTopMargin(0.09); pt->SetBottomMargin(0.); pt->SetTicks(1, 1);
  pb->SetLeftMargin(0.17); pb->SetRightMargin(0.04); pb->SetTopMargin(0.); pb->SetBottomMargin(0.46); pb->SetTicks(1, 1);
  pt->Draw(); pb->Draw();

  pt->cd();
  const double yMax = 1.45*TMath::Max(C.d->GetMaximum(), C.t->GetMaximum());
  TH1F *fr = gPad->DrawFrame(0., 0., 5., yMax);
  for(TAxis *ax : {fr->GetXaxis(), fr->GetYaxis()}){ ax->SetLabelFont(43); ax->SetLabelSize(34); ax->SetTitleFont(43); ax->SetTitleSize(38); ax->SetNdivisions(505); }
  fr->GetXaxis()->SetLabelSize(0); fr->GetYaxis()->SetTitle("(1/#it{N}_{tag}) d#it{N}_{tag}/d#it{p}_{T}^{rel} (GeV^{-1})"); fr->GetYaxis()->SetTitleOffset(1.45); fr->GetYaxis()->CenterTitle();
  fr->GetYaxis()->ChangeLabel(1, -1, 0.);   // the "0" against the ratio pad's top label
  THStack *st = new THStack("st", "");
  for(int F = NF - 1; F >= 0; F--){ C.c[F]->SetFillColor(colF[F]); C.c[F]->SetLineColor(colF[F]); st->Add(C.c[F]); }
  st->Draw("HIST SAME");
  styleH(C.d, hexData, markFilledCircle, 2.0); C.d->SetLineWidth(3); C.d->Draw("E1 X0 SAME");
  gPad->RedrawAxis();
  TLatex t; t.SetNDC(); t.SetTextFont(43); t.SetTextAlign(33);
  t.SetTextSize(36); t.DrawLatex(0.93, 0.87, isPP ? "pp" : Form("PbPb %s", cName[cls]));
  t.SetTextSize(32); t.DrawLatex(0.93, 0.79, Form("%.0f < #it{p}_{T}^{jet} < %.0f GeV", lo, hi));
  t.DrawLatex(0.93, 0.69, Form("CSVv2 > %.2f", wp));
  t.DrawLatex(0.93, 0.61, Form("#it{P}_{tag} = %.2f #pm %.2f", C.pur, C.epur));
  TLegend *lg = new TLegend(0.60, 0.23, 0.93, 0.54); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextFont(43); lg->SetTextSize(32);
  lg->AddEntry(C.d, "data", "pe"); for(int F = 0; F < NF; F++) lg->AddEntry(C.c[F], Form("%s jets", flLabel[F]), "f");
  lg->Draw();
  t.SetTextAlign(11); t.SetTextFont(63); t.SetTextSize(36); t.DrawLatex(0.17, 0.93, "CMS Internal");
  t.SetTextAlign(31); t.SetTextFont(43); t.SetTextSize(30); t.DrawLatex(0.96, 0.93, isPP ? "pp (5.02 TeV)" : "PbPb (5.02 TeV)");

  pb->cd();
  TH1F *fr2 = gPad->DrawFrame(0., 0.5, 5., 1.5);
  for(TAxis *ax : {fr2->GetXaxis(), fr2->GetYaxis()}){ ax->SetLabelFont(43); ax->SetLabelSize(34); ax->SetTitleFont(43); ax->SetTitleSize(38); }
  fr2->GetXaxis()->SetTitle(""); fr2->GetXaxis()->SetLabelOffset(0.03); fr2->GetXaxis()->SetTickLength(0.07); fr2->GetXaxis()->SetNdivisions(505);
  fr2->GetYaxis()->SetTitle("fit / data"); fr2->GetYaxis()->SetTitleOffset(1.45); fr2->GetYaxis()->CenterTitle(); fr2->GetYaxis()->SetNdivisions(503); fr2->GetYaxis()->ChangeLabel(-1, -1, 0.);   // the "1.5" on the seam
  TLine *u = new TLine(0., 1., 5., 1.); u->SetLineStyle(2); u->SetLineWidth(3); u->SetLineColor(kGray + 2); u->Draw();
  TH1D *q = (TH1D*) C.t->Clone("q"); q->SetDirectory(nullptr);
  for(int j = 1; j <= nPR; j++){ const double d = C.d->GetBinContent(j);
    if(d > 0.){ q->SetBinContent(j, C.t->GetBinContent(j)/d); q->SetBinError(j, C.t->GetBinContent(j)/d*C.d->GetBinError(j)/d); } else { q->SetBinContent(j, -999.); q->SetBinError(j, 0.); } }
  styleH(q, hexData, markFilledCircle, 2.0); q->SetLineWidth(3); q->Draw("E1 X0 SAME");
  gPad->RedrawAxis();
  t.SetTextFont(43); t.SetTextSize(38); t.SetTextAlign(31); t.DrawLatex(0.96, 0.09, "muon #it{p}_{T}^{rel} (GeV)");

  const TString wpTag = TString::Format("%.2f", wp).ReplaceAll(".", "p");
  savePdfTight(cv, Form("%s/figures/bPurity/PFJets_PbPb/csvV2/exampleFit_%s_%.0fto%.0f_wp%s_fit%g.pdf", repo, isPP ? "pp" : cTag[cls], lo, hi, wpTag.Data(), fitMax));
}
