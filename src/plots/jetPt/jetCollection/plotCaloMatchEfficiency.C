// Calo-match efficiency of PF jets: the fraction of inclusive akCs4PF jets with
// an akPu4Calo jet within caloMatchDr (0.2) of their axis, vs PF jet pT, per
// coarse centrality class. Intended as a jet ID: a combinatorial PF jet built
// from the UE pedestal should have a calo partner less often than a genuine
// one, so the efficiency should fall at low pT and in central events if fakes
// are what it removes.
//
// INPUT. A PbPb_scan.C PF-jet scan (useCaloJetsOverride off) from commit
// 9a80eafa or later. A calo-jet scan, or a forest without akPu4CaloJetAnalyzer,
// books the _caloMatched histograms but leaves them empty; the macro reports
// that rather than drawing zeros.
//
//   inclusive  h_inclRecoJetPt_caloMatched / h_inclRecoJetPt
//   tagged     h_inclRecoJetPt_inclRecoMuonTag_triggerOn_caloMatched
//              / h_inclRecoJetPt_inclRecoMuonTag_triggerOn
//   dR         h_caloJetDr_inclRecoJetPt, h_caloJetDr_inclRecoJetPt_inclRecoMuonTag_triggerOn
//
// NORMALIZATION. Each numerator is a subset of its own denominator -- same
// jets, weight and trigger gate -- so no event count enters and the h_vz /
// h_vz_triggerOn pairing does not arise. Errors are binomial (TH1::Divide "B").
//
// dR FIGURE. Distance from each PF jet to its closest calo jet, unit area over
// [0,1], with the match cut marked. A PF jet in an event with no calo jet at
// all sits in the overflow (filled at dR = 9.9); it counts in the area and its
// fraction is printed, so the drawn shape is not renormalized to hide it.
//
// Usage: root -l -b -q 'plotCaloMatchEfficiency.C("/path/to/PbPb_scan_output.root")'
// Run from: src/plots/jetPt/jetCollection/

#include "../../../../headers/plotting/coarseCent.h"
#include "../../../../headers/plotting/plotStyle.h"
#include "../../../../headers/plotting/ratioPanel.h"

const char  *outDir      = "../../../../figures/jetCollection/";
const double caloMatchDr = 0.2;   // must match PbPb_scan.C

// 5 GeV input bins on [0,500]; every edge lands on a boundary
const double edgePt[] = {20, 30, 40, 50, 60, 70, 80, 100, 120, 150, 200, 300};
const int    nEdgePt  = (int)(sizeof(edgePt)/sizeof(double)) - 1;

// jet-pT windows for the dR figure
const int    NDrWin = 3;
const double drWinLo[NDrWin] = {30,  60, 100};
const double drWinHi[NDrWin] = {60, 100, 200};

const char *classHex[NCoarse]  = {okabeHex[6], okabeHex[1], okabeHex[3], okabeHex[5]};
const int   classMark[NCoarse] = {markFilledCircle, markFilledSquare, markFilledDiamond, markCross};
// diamond and cross draw visibly smaller than circle/square at equal size
const double classMarkSize[NCoarse] = {1.2, 1.1, 1.7, 1.5};

// Binomial efficiency num/den. Bins with an empty denominator are undefined
// and pushed to kAbsent so they are not drawn.
TH1D* efficiency(TH1D *num, TH1D *den, const char *name)
{
  TH1D *e = (TH1D*) num->Clone(name);
  e->SetDirectory(nullptr);
  e->Divide(num, den, 1., 1., "B");
  for(int b = 1; b <= e->GetNbinsX(); b++)
    if(den->GetBinContent(b) <= 0.){ e->SetBinContent(b, kAbsent); e->SetBinError(b, 0.); }
  return e;
}

// One panel: efficiency vs pT, the four classes overlaid. Returns false if any
// class is missing or the numerators are all empty.
bool plotEfficiency(TFile *f, const char *denBase, const char *numBase,
                    const char *tag, const char *selLabel)
{
  TH1D *eff[NCoarse];
  double numTot = 0.;
  for(int ci = 0; ci < NCoarse; ci++){
    TH1D *den = coarseSum1(f, denBase, ci, tag);
    TH1D *num = coarseSum1(f, numBase, ci, tag);
    if(!den || !num){
      printf("  %s: %s or %s missing in %s -- skipped\n", tag, numBase, denBase, coarseLabel[ci]);
      return false;
    }
    numTot += num->Integral();
    TH1D *denR = rebinTo(den, nEdgePt, edgePt, Form("den_%s_%d", tag, ci));
    TH1D *numR = rebinTo(num, nEdgePt, edgePt, Form("num_%s_%d", tag, ci));
    eff[ci] = efficiency(numR, denR, Form("eff_%s_%d", tag, ci));
    styleH(eff[ci], classHex[ci], classMark[ci], classMarkSize[ci]);

    printf("  %s %-7s:", tag, coarseLabel[ci]);
    for(int b = 1; b <= nEdgePt; b++){
      if(denR->GetBinContent(b) > 0.) printf(" %5.3f", eff[ci]->GetBinContent(b));
      else printf("   -  ");
    }
    printf("\n");
    delete den; delete num; delete denR; delete numR;
  }
  if(numTot <= 0.){
    printf("  %s: %s is empty in every class -- calo scan, or no calo tree in the forest?\n", tag, numBase);
    return false;
  }

  TCanvas *c = new TCanvas(Form("c_eff_%s", tag), "", 800, 700);
  c->SetLeftMargin(0.14); c->SetBottomMargin(0.13); c->SetTopMargin(0.08);
  TH1D *frame = eff[0];
  frame->SetTitle("");
  frame->GetXaxis()->SetRangeUser(edgePt[0], edgePt[nEdgePt]);
  frame->GetXaxis()->SetTitle("PF jet p_{T} [GeV]");
  frame->GetYaxis()->SetTitle(Form("fraction with calo jet within #DeltaR < %.1f", caloMatchDr));
  frame->GetXaxis()->SetTitleSize(0.048); frame->GetXaxis()->SetLabelSize(0.042);
  frame->GetYaxis()->SetTitleSize(0.048); frame->GetYaxis()->SetLabelSize(0.042);
  frame->GetYaxis()->SetTitleOffset(1.3);
  frame->SetMinimum(0.); frame->SetMaximum(1.3);   // headroom for the header above unity
  frame->Draw("E");
  for(int ci = 1; ci < NCoarse; ci++) eff[ci]->Draw("E same");

  TLine *one = unityLine(edgePt[0], edgePt[nEdgePt]);
  one->Draw();

  TLegend *leg = makeLegend(0.55, 0.16, 0.88, 0.40, 0.040);
  for(int ci = 0; ci < NCoarse; ci++) leg->AddEntry(eff[ci], coarseLabel[ci], "lp");
  leg->Draw();

  TLatex lat; lat.SetNDC(); lat.SetTextFont(42); lat.SetTextSize(0.040);
  lat.DrawLatex(0.17, 0.86, Form("PbPb, akCs4PF matched to akPu4Calo, |#eta^{jet}| < 1.6"));
  lat.DrawLatex(0.17, 0.81, selLabel);

  savePdfTight(c, Form("%scaloMatchEfficiency_%s.pdf", outDir, tag));
  return true;
}

// dR to the closest calo jet in one pT window, four classes overlaid, unit
// area including the overflow.
void plotDr(TFile *f, const char *base, const char *tag, const char *selLabel, int wi)
{
  TH1D *p[NCoarse];
  double ymax = 0.;
  for(int ci = 0; ci < NCoarse; ci++){
    TH2D *h2 = coarseSum2(f, base, ci, Form("%s_w%d", tag, wi));
    if(!h2){ printf("  %s missing in %s -- dR skipped\n", base, coarseLabel[ci]); return; }
    // jet pT is the X axis here, so project Y in an X window
    int b1 = h2->GetXaxis()->FindBin(drWinLo[wi] + 1e-6);
    int b2 = h2->GetXaxis()->FindBin(drWinHi[wi] - 1e-6);
    p[ci] = h2->ProjectionY(Form("dr_%s_%d_%d", tag, wi, ci), b1, b2);
    p[ci]->SetDirectory(nullptr);
    delete h2;
    double all = p[ci]->Integral(0, p[ci]->GetNbinsX() + 1);
    if(all <= 0.){ printf("  %s %s: empty -- dR skipped\n", tag, coarseLabel[ci]); return; }
    int bCut = p[ci]->FindBin(caloMatchDr - 1e-6);
    printf("  dR %s %3.0f-%3.0f GeV %-7s: matched %.3f, no calo jet in event %.4f\n",
           tag, drWinLo[wi], drWinHi[wi], coarseLabel[ci],
           p[ci]->Integral(1, bCut)/all, p[ci]->GetBinContent(p[ci]->GetNbinsX() + 1)/all);
    p[ci]->Scale(1./all);
    styleH(p[ci], classHex[ci], classMark[ci], 0.8*classMarkSize[ci]);
    ymax = TMath::Max(ymax, p[ci]->GetMaximum());
  }

  TCanvas *c = new TCanvas(Form("c_dr_%s_%d", tag, wi), "", 800, 700);
  c->SetLeftMargin(0.14); c->SetBottomMargin(0.13); c->SetTopMargin(0.08);
  p[0]->SetTitle("");
  p[0]->GetXaxis()->SetRangeUser(0., 0.6);
  p[0]->GetXaxis()->SetTitle("#DeltaR(PF jet, closest calo jet)");
  p[0]->GetYaxis()->SetTitle("fraction of PF jets");
  p[0]->GetXaxis()->SetTitleSize(0.048); p[0]->GetXaxis()->SetLabelSize(0.042);
  p[0]->GetYaxis()->SetTitleSize(0.048); p[0]->GetYaxis()->SetLabelSize(0.042);
  p[0]->GetYaxis()->SetTitleOffset(1.3);
  p[0]->SetMinimum(0.); p[0]->SetMaximum(ymax*1.3);
  p[0]->Draw("E");
  for(int ci = 1; ci < NCoarse; ci++) p[ci]->Draw("E same");

  TLine *cut = new TLine(caloMatchDr, 0., caloMatchDr, ymax*1.3);
  cut->SetLineStyle(2); cut->SetLineWidth(2);
  cut->Draw();

  TLegend *leg = makeLegend(0.62, 0.55, 0.88, 0.80, 0.040);
  for(int ci = 0; ci < NCoarse; ci++) leg->AddEntry(p[ci], coarseLabel[ci], "lp");
  leg->Draw();

  TLatex lat; lat.SetNDC(); lat.SetTextFont(42); lat.SetTextSize(0.040);
  lat.DrawLatex(0.17, 0.86, Form("PbPb akCs4PF, %.0f < p_{T}^{jet} < %.0f GeV", drWinLo[wi], drWinHi[wi]));
  lat.DrawLatex(0.17, 0.81, selLabel);

  savePdfTight(c, Form("%scaloMatchDr_%s_pt%.0fto%.0f.pdf", outDir, tag, drWinLo[wi], drWinHi[wi]));
}

void plotCaloMatchEfficiency(const char *path)
{
  initPlotStyle();
  gSystem->mkdir(outDir, kTRUE);

  TFile *f = TFile::Open(path);
  if(!f || f->IsZombie()){ printf("cannot open %s\n", path); return; }

  TNamed *prov = nullptr;
  f->GetObject("provenance", prov);
  if(prov) printf("provenance: %s\n", prov->GetTitle());

  printf("efficiency per bin, edges:");
  for(int b = 0; b <= nEdgePt; b++) printf(" %.0f", edgePt[b]);
  printf("\n");

  bool okIncl = plotEfficiency(f, "h_inclRecoJetPt", "h_inclRecoJetPt_caloMatched",
                               "inclusive", "inclusive jets");
  bool okTag  = plotEfficiency(f, "h_inclRecoJetPt_inclRecoMuonTag_triggerOn",
                               "h_inclRecoJetPt_inclRecoMuonTag_triggerOn_caloMatched",
                               "muTagged", "#mu-tagged jets, HLT_HIL3Mu12");

  for(int wi = 0; wi < NDrWin; wi++){
    if(okIncl) plotDr(f, "h_caloJetDr_inclRecoJetPt", "inclusive", "inclusive jets", wi);
    if(okTag)  plotDr(f, "h_caloJetDr_inclRecoJetPt_inclRecoMuonTag_triggerOn", "muTagged",
                      "#mu-tagged jets, HLT_HIL3Mu12", wi);
  }
}
