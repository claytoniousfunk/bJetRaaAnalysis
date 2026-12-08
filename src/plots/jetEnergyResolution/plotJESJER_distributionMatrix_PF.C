// The pT^reco / pT^gen distribution behind every point of the PF JES and JER
// figures, as a matrix: rows = gen-pT bins, columns = pp and the PbPb classes,
// peripheral to central. Each cell prints the mean and standard deviation it
// contributes, which are the plotted scale and resolution.
//
// Inclusive jets: the points of JESJER_PFJets_simple.pdf, 19 gen bins over 60-300
// GeV, from h_matchedRecoJetPtOverGenJetPt_genJetPt_allJets[_C1..C4] of the
// 2026-09-21 scans, the inputs of jetEnergyResolutionCalculator_pt.C. Every moment
// is checked against rootFiles/JES, rootFiles/JER; the largest difference is printed.
//
// Muon-tagged b jets: the points of JESJER_muTagged_caloVsPF.pdf, 6 gen windows
// over 60-300 GeV, with its inputs and moments (included from that macro). The
// scans have no reco / gen map for tagged jets, only the 5 GeV response map, so
// the drawn shape spreads each (reco, gen) cell over its area. Without that the
// ratio of bin centers is spiky at low pT. The printed moments use bin centers,
// as the plotted points do.
//
// Each cell is unit area with its own y scale, so compare shapes, not heights.
//
// Figures, in figures/jetEnergyResolution/:
//   distributionMatrix_PF_inclusive_1.pdf, _2.pdf   60-160, 160-300 GeV
//   distributionMatrix_PF_muTaggedB.pdf
// With (true) the same for calo jets, from the calo inputs of the same two macros:
//   distributionMatrix_calo_{inclusive_1,inclusive_2,muTaggedB}.pdf
// Usage: root -l -b -q 'plotJESJER_distributionMatrix_PF.C'   (calo: '...PF.C(true)')
// Run from: src/plots/jetEnergyResolution/

#include "plotMuTaggedJES_caloVsPF.C"
#include "../../../headers/functions/removeWeightOutliers.h"

const int nCol = 5;
const char *colLabel[nCol] = {"pp", "50-80%", "30-50%", "10-30%", "0-10%"};
const int colCls[nCol] = {-1, 3, 2, 1, 0};       // coarseCent.h class, -1 = pp
const int colC[nCol] = {0, 4, 3, 2, 1};          // _C<i> of the 2026-09-21 files, file suffix of rootFiles/JES
const double xLoM = 0., xHiM = 2.;
bool useCalo = false;
const char *outDirM = "/home/clayton/Analysis/code/bJetRaaAnalysis/figures/jetEnergyResolution/";

struct MCell { TH1D *h = nullptr; double mu = 0., sig = 0.; };

// one page: rows of cells, gen label at the left, class on top, x axis on the bottom row
void drawMatrix(std::vector<std::vector<MCell>> &cells, const std::vector<TString> &rowLab, const char *hex, const TString titleS, const TString outNameS)
{
  const char *title = titleS.Data(), *outName = outNameS.Data();   // copies: the callers pass Form(), whose buffer the Form() calls below overwrite
  const int nRow = cells.size();
  const double rowPx = 165., topPx = 110., botPx = 100., W = 1500.;
  const double H = topPx + botPx + nRow * rowPx;
  const double xL = 0.105, xR = 0.012, cw = (1. - xL - xR) / nCol;
  const double fT = topPx / H, fB = botPx / H, ch = (1. - fT - fB) / nRow;
  TCanvas *cv = new TCanvas(Form("cv_%s", outName), "", (int) W, (int) H);

  for(int r = 0; r < nRow; r++) for(int c = 0; c < nCol; c++){
    cv->cd();
    const bool bot = r == nRow - 1;
    const double y1 = bot ? 0. : 1. - fT - (r + 1) * ch, y2 = 1. - fT - r * ch;
    TPad *p = new TPad(Form("p_%s_%d_%d", outName, r, c), "", xL + c * cw, y1, xL + (c + 1) * cw, y2);
    p->SetLeftMargin(0.03); p->SetRightMargin(0.03); p->SetTopMargin(0.); p->SetBottomMargin(bot ? fB / (ch + fB) : 0.);
    p->SetTicks(1, 0); p->Draw(); p->cd();
    MCell &m = cells[r][c];
    TH1D *fr = new TH1D(Form("fr_%s_%d_%d", outName, r, c), "", 1, xLoM, xHiM);
    fr->SetStats(0);
    fr->SetMinimum(0.); fr->SetMaximum(m.h ? 1.40 * m.h->GetMaximum() : 1.);
    TAxis *ax = fr->GetXaxis();
    ax->SetLabelFont(43); ax->SetLabelSize(bot ? 25 : 0);     ax->SetTickLength(0.05 * rowPx / (p->GetHNDC() * H)); ax->SetNdivisions(504);
    ax->ChangeLabel(-1, -1, -1, -1, -1, -1, c == nCol - 1 ? "2" : " ");
    fr->GetYaxis()->SetLabelSize(0); fr->GetYaxis()->SetTickLength(0.); fr->GetYaxis()->SetNdivisions(0);
    fr->Draw("axis");
    TLine *one = new TLine(1., 0., 1., fr->GetMaximum()); one->SetLineStyle(2); one->SetLineColor(kGray + 2); one->SetLineWidth(2); one->Draw();
    if(!m.h) continue;
    styleLine(m.h, hex, 2); m.h->SetFillStyle(0); m.h->Draw("hist same");
    TLatex t; t.SetNDC(); t.SetTextFont(43); t.SetTextSize(25); t.SetTextAlign(33);
    const double yTop = 1. - 0.10 * rowPx / (p->GetHNDC() * H);
    t.DrawLatex(0.95, yTop, Form("#mu %.3f", m.mu));
    t.DrawLatex(0.95, yTop - 0.17 * rowPx / (p->GetHNDC() * H), Form("#sigma %.3f", m.sig));
  }

  cv->cd();
  TLatex t; t.SetNDC(); t.SetTextFont(43); t.SetTextSize(29); t.SetTextAlign(21);
  for(int c = 0; c < nCol; c++) t.DrawLatex(xL + (c + 0.5) * cw, 1. - fT + 8. / H, colLabel[c]);
  t.SetTextSize(25); t.SetTextAlign(32);
  for(int r = 0; r < nRow; r++) t.DrawLatex(xL - 0.006, 1. - fT - (r + 0.5) * ch, rowLab[r]);
  t.SetTextSize(25); t.SetTextAlign(31); t.DrawLatex(xL - 0.006, 1. - fT + 8. / H, "#it{p}_{T}^{gen} (GeV)");
  t.SetTextSize(31); t.SetTextAlign(22); t.DrawLatex(xL + 0.5 * (1. - xL - xR), 28. / H, "#it{p}_{T}^{reco} / #it{p}_{T}^{gen}");
  t.SetTextAlign(13); t.SetTextFont(63); t.SetTextSize(29); t.DrawLatex(0.012, 1. - 12. / H, "CMS Internal");
  t.SetTextFont(43); t.SetTextSize(26); t.SetTextAlign(33); t.DrawLatex(1. - xR, 1. - 12. / H, title);
  savePdfTight(cv, Form("%s%s.pdf", outDirM, outName));
}

// inclusive jets: projection of the stored reco / gen map, moments as the calculator takes them
void inclusiveCells(std::vector<std::vector<MCell>> &all, std::vector<TString> &lab)
{
  const int n = 19;
  const double edges[n + 1] = {60,70,80,90,100,110,120,130,140,150,160,170,180,190,200,210,220,240,260,300};
  TFile *fp = TFile::Open(Form("%sPYTHIA/PYTHIA_DiJet_response_%smanualJEC_pThat-15_mu12_pTmu-15_tight_jetTrkMaxFilter_doPThatCorrelationFilterTight_2026-9-21.root", rp, useCalo ? "caloJets_" : ""));
  TFile *fh = TFile::Open(Form("%sPYTHIAHYDJET/PYTHIAHYDJET_response_DiJet_%smanualJEC_pThat-15_mu12_pTmu-15_tight_vzReweight_hiBinReweight_hiBinShift-10_jetTrkMaxFilter_doPThatCorrelationFilterTight_2026-9-21.root", rp, useCalo ? "caloJets_" : ""));
  double maxDM = 0., maxDS = 0.;
  all.assign(n, std::vector<MCell>(nCol));
  for(int c = 0; c < nCol; c++){
    TH2D *m = colC[c] == 0 ? (TH2D*) fp->Get("h_matchedRecoJetPtOverGenJetPt_genJetPt_allJets")
                           : (TH2D*) fh->Get(Form("h_matchedRecoJetPtOverGenJetPt_genJetPt_allJets_C%d", colC[c]));
    if(!m){ printf("ERROR: inclusive map missing, column %s\n", colLabel[c]); return; }
    const char *coll = useCalo ? "caloJets" : "PFJets";
    TString sfx = colC[c] == 0 ? TString("pp") : TString::Format("C%d", colC[c]);
    TFile *fJ = TFile::Open(TString("../../../rootFiles/JES/JES_") + coll + "_" + sfx + ".root"), *fR = TFile::Open(TString("../../../rootFiles/JER/JER_") + coll + "_" + sfx + ".root");
    TH1D *rJ = (TH1D*) fJ->Get("JES_result_i"), *rR = (TH1D*) fR->Get("JER_result_i");
    for(int g = 0; g < n; g++){
      int b1 = m->GetYaxis()->FindBin(edges[g] + 0.001), b2 = m->GetYaxis()->FindBin(edges[g + 1] - 0.001);
      TH1D *h = m->ProjectionX(Form("inc_%d_%d", c, g), b1, b2);
      h->SetDirectory(nullptr);
      removeWeightOutliers(h);   // as jetEnergyResolutionCalculator_pt.C does
      all[g][c].mu = h->GetMean(); all[g][c].sig = h->GetStdDev();
      maxDM = TMath::Max(maxDM, fabs(all[g][c].mu - rJ->GetBinContent(g + 1)));
      maxDS = TMath::Max(maxDS, fabs(all[g][c].sig - rR->GetBinContent(g + 1)));
      TH1D *d = (TH1D*) h->Rebin(4, Form("incD_%d_%d", c, g));   // 0.04 wide; Rebin(int) with a name returns a new histogram
      d->SetDirectory(nullptr);
      d->Scale(1. / d->Integral());
      all[g][c].h = d;
    }
    fJ->Close(); fR->Close();
  }
  printf("inclusive: largest |this - rootFiles/JES,JER| over all 95 points: mean %.5f, sigma %.5f\n", maxDM, maxDS);
  for(int g = 0; g < n; g++) lab.push_back(Form("%.0f-%.0f", edges[g], edges[g + 1]));
}

// muon-tagged b: reco / gen of each map cell spread over the cell (10 x 10 sub-points), same selection as moments()
TH1D *ratioShape(TH2D *m, double genLo, double genHi, const char *name)
{
  const int nx = 40, nSub = 10;
  TH1D *h = new TH1D(name, "", nx, xLoM, xHiM);
  h->SetDirectory(nullptr);
  double frac[nx + 2];
  for(int iy = 1; iy <= m->GetNbinsY(); iy++){
    double gc = m->GetYaxis()->GetBinCenter(iy), gw = m->GetYaxis()->GetBinWidth(iy);
    if(gc < genLo || gc >= genHi) continue;
    for(int ix = 1; ix <= m->GetNbinsX(); ix++){
      double rc = m->GetXaxis()->GetBinCenter(ix), rw = m->GetXaxis()->GetBinWidth(ix), w = m->GetBinContent(ix, iy);
      if(rc < recoFloor || w <= 0.) continue;
      for(int k = 0; k < nx + 2; k++) frac[k] = 0.;
      for(int a = 0; a < nSub; a++) for(int b = 0; b < nSub; b++){
        double re = rc + rw * ((a + 0.5) / nSub - 0.5), ge = gc + gw * ((b + 0.5) / nSub - 0.5);
        frac[h->FindBin(re / ge)] += 1. / (nSub * nSub);
      }
      for(int k = 1; k <= nx; k++) h->SetBinContent(k, h->GetBinContent(k) + frac[k] * w);
    }
  }
  if(h->Integral() > 0.) h->Scale(1. / h->Integral());
  return h;
}

void muTaggedCells(std::vector<std::vector<MCell>> &all, std::vector<TString> &lab)
{
  const int n = 6;   // the plotted windows; the summary figure stops at 295 GeV
  all.assign(n, std::vector<MCell>(nCol));
  for(int c = 0; c < nCol; c++){
    TH2D *m = getMap(colCls[c] < 0 ? (useCalo ? ppCalo : ppPF) : (useCalo ? phCalo : phPF), colCls[c], true);
    if(!m) return;
    TH1D *mu = new TH1D(Form("muM_%d", c), "", nGen, genEdges), *sig = new TH1D(Form("sigM_%d", c), "", nGen, genEdges);
    moments(m, mu, sig);
    printf("muon-tagged b %-7s mean:", colLabel[c]);
    for(int g = 0; g < n; g++){
      all[g][c].mu = mu->GetBinContent(g + 1); all[g][c].sig = sig->GetBinContent(g + 1);
      all[g][c].h = ratioShape(m, genEdges[g], genEdges[g + 1], Form("mt_%d_%d", c, g));
      printf(" %.3f", all[g][c].mu);
    }
    printf("  sigma:");
    for(int g = 0; g < n; g++) printf(" %.3f", all[g][c].sig);
    printf("\n");
  }
  for(int g = 0; g < n; g++) lab.push_back(Form("%.0f-%.0f", genEdges[g], genEdges[g + 1]));
}

void plotJESJER_distributionMatrix_PF(bool calo = false)
{
  useCalo = calo;
  initPlotStyle();
  gErrorIgnoreLevel = kWarning;

  std::vector<std::vector<MCell>> inc, mt;
  std::vector<TString> incLab, mtLab;
  inclusiveCells(inc, incLab);
  muTaggedCells(mt, mtLab);
  if(inc.empty() || mt.empty()) return;

  const int nFirst = 10;   // 60-160 GeV on the first page
  std::vector<std::vector<MCell>> inc1(inc.begin(), inc.begin() + nFirst), inc2(inc.begin() + nFirst, inc.end());
  std::vector<TString> lab1(incLab.begin(), incLab.begin() + nFirst), lab2(incLab.begin() + nFirst, incLab.end());
  const char *cl = calo ? "calo" : "PF";
  TString tInc = Form("Inclusive %s jets, PYTHIA (pp), PYTHIA+HYDJET (PbPb)", cl);
  drawMatrix(inc1, lab1, hexMC, tInc, Form("distributionMatrix_%s_inclusive_1", cl));
  drawMatrix(inc2, lab2, hexMC, tInc, Form("distributionMatrix_%s_inclusive_2", cl));
  drawMatrix(mt, mtLab, hexCorrected, Form("Muon-tagged b %s jets, PYTHIA (pp), PYTHIA+HYDJET (PbPb)", cl), Form("distributionMatrix_%s_muTaggedB", cl));
}
