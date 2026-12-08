// Representative muon ptRel and CSVv2 distributions by flavor (b / c / light), pp (PYTHIA) and 0-10% PbPb
// (PYTHIA+HYDJET), in ONE jet-pT window of the purity fit (2026-12-07, user: to complement the CSVv2 text of the AN). The templates are those of the nominal fit, built by plotTemplateShapesByFlavor_PF.C
// (included): ptRel in its 0.2 GeV bins, CSVv2 in its 25 bins (jets without a value in the first), unit area.
// 2 x 2: columns pp, 0-10%; rows ptRel, CSVv2.
// Figure: figures/bPurity/PFJets_PbPb/csvV2/templateShapes/flavorShapesExample_<lo>to<hi>.pdf
// Usage (from src/plots/bPurity/):  root -l -b -q 'plotFlavorShapesExample_PF.C(150., 200.)'
#include "plotTemplateShapesByFlavor_PF.C"

void plotFlavorShapesExample_PF(double lo = 150., double hi = 200.){
  using namespace tshape; using namespace plow; using namespace pcut;
  K = 25; for(int k = 0; k < K; k++) catUp[k] = (k + 1.)/K; catUp[K - 1] = 1.01;   // the fit's CSVv2 bins
  setJetCollection("PFJets"); initPlotStyle(); gStyle->SetOptStat(0);
  Win X[2];
  TFile *fD = TFile::Open(Form("%s/%s", repo, dataName)), *fM = TFile::Open(Form("%s/%s", repo, mcName));
  TFile *fDpb = TFile::Open(Form("%s/%s", repo, dataPbPb));
  for(int s = 0; s < NS; s++) fS[s] = TFile::Open(Form("%s/%s", repo, Form(phFmt, sName[s])));
  if(!fD || !fM || !fDpb || !fS[0] || !fS[1] || !fS[2]){ printf("ERROR: inputs\n"); return; }
  double nb = 0., nl = 0.;
  if(!buildPP(fD, fM, lo, hi, X[0]) || !buildPb(fDpb, 0, lo, hi, X[1], nb, nl)) return;   // class 0 = 0-10%
  Cell c[2][2];   // [row: ptRel, CSVv2][column: pp, 0-10%]
  for(int s = 0; s < 2; s++){ c[0][s] = makeCell(X[s], -1, Form("ex_%d", s)); c[1][s] = makeCsvCell(X[s], Form("exc_%d", s)); }

  const char *sysName[2] = {"pp  (PYTHIA)", "PbPb 0-10%  (PYTHIA+HYDJET)"};
  const char *xTit[2] = {"muon #it{p}_{T}^{rel} (GeV)", "CSVv2 discriminant"};
  const char *yTit[2] = {"fraction per 0.2 GeV", "fraction per 0.04"};
  const int colF[NF] = {TColor::GetColor(okabeHex[1]), TColor::GetColor(okabeHex[5]), TColor::GetColor(okabeHex[2])};
  const int ls[NF] = {1, 2, 3};
  const char *leg[NF] = {"b jets", "c jets", "light jets"};

  const double cw = 1400., ch = 1200.;
  TCanvas *cv = new TCanvas("cvEx", "", cw, ch);
  const double L = 130., R = 25., T = 80., B = 105., gap = 105.;   // pixels
  const double w = (cw - L - R)/2., h = (ch - T - B - gap)/2.;
  const int fLab = 34, fTit = 40;
  for(int r = 0; r < 2; r++){
    double yMax = 0.;
    for(int s = 0; s < 2; s++) for(int F = 0; F < NF; F++) yMax = TMath::Max(yMax, c[r][s].s[F]->GetMaximum());
    yMax *= r == 0 ? 1.15 : 1.25;
    const double xMax = r == 0 ? 5. : 1.;
    const double top = ch - T - r*(h + gap);   // frame top, pixels from the bottom
    for(int s = 0; s < 2; s++){
      cv->cd();
      const double x1 = s == 0 ? 0. : L + w, x2 = s == 0 ? L + w : cw;
      TPad *p = new TPad(Form("p%d%d", r, s), "", x1/cw, (top - h - 60.)/ch, x2/cw, top/ch);
      p->SetLeftMargin(s == 0 ? L/(x2 - x1) : 0.); p->SetRightMargin(s == 1 ? R/(x2 - x1) : 0.);
      p->SetTopMargin(0.); p->SetBottomMargin(60./(h + 60.)); p->SetTicks(1, 1); p->Draw(); p->cd();
      TH1F *fr = p->DrawFrame(0., 0., xMax, yMax);
      for(TAxis *a : {fr->GetXaxis(), fr->GetYaxis()}){ a->SetTitle(""); a->SetLabelFont(43); a->SetLabelSize(fLab); a->SetNdivisions(505); }
      fr->GetXaxis()->SetLabelOffset(0.012);
      if(s == 1) fr->GetYaxis()->SetLabelSize(0);
      fr->GetYaxis()->ChangeLabel(1, -1, 0.); fr->GetYaxis()->ChangeLabel(-1, -1, 0.);   // zero and the top label (clipped)
      if(s == 0) fr->GetXaxis()->ChangeLabel(-1, -1, 0.);                                 // seam between the columns
      if(s == 1) fr->GetXaxis()->ChangeLabel(1, -1, 0.);
      for(int F = NF - 1; F >= 0; F--){
        TH1D *hs = c[r][s].s[F]; hs->SetLineColor(colF[F]); hs->SetMarkerSize(0); hs->SetLineWidth(4); hs->SetLineStyle(ls[F]);
        hs->Draw("HIST SAME");
        TH1D *e = (TH1D*) hs->Clone(Form("%s_e", hs->GetName())); e->SetLineStyle(1); e->SetLineWidth(2); e->Draw("E1 X0 SAME");
      }
      TLatex la; la.SetNDC(); la.SetTextFont(43); la.SetTextSize(fLab);
      la.SetTextAlign(r == 0 ? 33 : 13);
      la.DrawLatex(r == 0 ? 1. - p->GetRightMargin() - 0.04 : p->GetLeftMargin() + 0.04, 0.94, sysName[s]);
      if(r == 0 && s == 0){
        TLegend *lg = new TLegend(0.57, 0.53, 0.95, 0.83); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextFont(43); lg->SetTextSize(fLab);
        for(int F = 0; F < NF; F++) lg->AddEntry(c[r][s].s[F], leg[F], "l");
        lg->Draw();
      }
      p->RedrawAxis();
    }
    cv->cd();
    TLatex t; t.SetNDC(); t.SetTextFont(43); t.SetTextSize(fTit);
    t.SetTextAlign(31); t.DrawLatex(1. - R/cw, (top - h - 92.)/ch, xTit[r]);
    t.SetTextAngle(90); t.SetTextAlign(33); t.DrawLatex(0.008, top/ch, yTit[r]);
  }
  cv->cd();
  TLatex t; t.SetNDC(); t.SetTextFont(63); t.SetTextSize(46); t.DrawLatex(L/cw, 1. - 55./ch, "CMS");
  t.SetTextFont(53); t.SetTextSize(36); t.DrawLatex((L + 115.)/cw, 1. - 55./ch, "Simulation Internal");
  t.SetTextFont(43); t.SetTextAlign(31);
  t.DrawLatex(1. - R/cw, 1. - 55./ch, Form("5.02 TeV,  %.0f < #it{p}_{T}^{jet} < %.0f GeV", lo, hi));
  const TString out = Form("%s/figures/bPurity/PFJets_PbPb/csvV2/templateShapes/flavorShapesExample_%.0fto%.0f.pdf", repo, lo, hi);
  savePdfTight(cv, out);
  printf("figure %s\n", out.Data());
}
