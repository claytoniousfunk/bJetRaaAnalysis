// Optimal Bayes iterations of the PF b-jet unfolding with a DATA-DRIVEN PRIOR, against the MC prior,
// on two closure truths (2026-11-19, user: "rerun the n_opt calculation with a data-driven prior").
// Copy of optimalIterations_bJets_PF_MCprior.C (same responses, clipping, JER nominal, data errors,
// pseudo-measurement, MSE and 5% plateau rule), changed:
//   prior    "DD": at every N the response's gen rows are tilted by (g/100)^-k, k fitted on the
//            (pseudo-)measurement at that N with fitPriorTilt (dataDrivenPrior.h, fit 80-200 GeV),
//            exactly as the chain did with bUseDataDrivenPrior = true; "MC": the response as it is.
//   truths   "tilt03"   the nominal closure, gen rows x (g_c/100)^+0.3 clamped to [40, 500] GeV
//            "dataLike" gen rows weighted to the DATA: unfolded data (data-driven prior, N = nRefDL)
//                       / MC truth, interpolated in (log g, log ratio) between the 80-200 GeV bin
//                       centres and frozen outside (rvu::dataLikeTilt). Not a power law, so the
//                       power-law prior cannot match it exactly: the test of the prior's form.
// The variance is RooUnfold's propagation of the pseudo-measurement errors at fixed prior; the
// fluctuation of the fitted k is not included (it would add to the DD variance).
//
// Output: rootFiles/unfoldTest/optimalIterations_bJets_PF_DDprior<inTag>.root
//         (g_{mse,bias2,var}_<truth>_<prior>_<sys>, h_uOverT_<truth>_<prior>_<sys> at its N_opt,
//          optimalN_<truth>_<prior>), figures/unfoldTest/optimalIterations_bJets_PF_DDprior<inTag>.pdf
// Usage, from src/unfoldTest/ (7-bin nominal inputs):
//   BJET_NITER=opt root -l -b -q -e '#define BJET_PT_7BINS 1' \
//     -e 'gSystem->Load("/home/clayton/Programs/RooUnfold/build/libRooUnfold.so"); gInterpreter->AddIncludePath("/home/clayton/Programs/RooUnfold/build");' \
//     'optimalIterations_bJets_PF_DDprior.C("_csvV2_2D7bins_nIterOpt")'
#include "TFile.h"
#include "TSystem.h"
#include "TCanvas.h"
#include "TLatex.h"
#include "TGraph.h"
#include "TVectorD.h"
#include "../../headers/functions/jetCollectionInputs.h"
#include "../../headers/plotting/coarseCent.h"
#include "../../headers/plotting/plotStyle.h"
#include "../../headers/functions/dataDrivenPrior.h"
#if !(defined(__CINT__) || defined(__CLING__)) || defined(__ACLIC__)
#include "RooUnfoldResponse.h"
#include "RooUnfoldBayes.h"
#endif
#include "../../headers/functions/bJetUnfoldExt.h"
#include "../../headers/functions/clipResponseOutliers.h"
#include "../../headers/functions/jerSmear.h"
#include "../../headers/functions/reverseUnfoldReweightCore.h"

namespace oidd {
const char *base = "/home/clayton/Analysis/code/bJetRaaAnalysis";
int NMax = 10;
const int nRefDL = 4;   // N of the data-driven-prior unfolding of the data that defines the data-like truth
const double floorB = bRecoFloorPF(), kClosure = 0.3, fitLo = 80.;

// measurement on the rvu edges, counts (pp h_bJetPt is dN/dpT -> x width)
TH1D* toEdges(TH1D *h, bool density, const char *name){
  TH1D *o = new TH1D(name, "", rvu::NEdge - 1, rvu::edges); o->SetDirectory(nullptr); o->Sumw2();
  for(int b = 1; b < rvu::NEdge; b++){
    int j = h->FindBin(o->GetBinCenter(b)); if(j < 1 || j > h->GetNbinsX()) continue;
    if(fabs(h->GetBinLowEdge(j) - rvu::edges[b-1]) > 1e-6 || fabs(h->GetXaxis()->GetBinUpEdge(j) - rvu::edges[b]) > 1e-6) continue;
    const double w = density ? h->GetBinWidth(j) : 1.;
    o->SetBinContent(b, h->GetBinContent(j)*w); o->SetBinError(b, h->GetBinError(j)*w);
  }
  return o;
}
TH1D* pseudoMeas(const TH2D *P, TH1D *relSrc, const char *name){
  TH1D *pd = rvu::recoOnEdges(P, name);
  for(int b = 1; b < rvu::NEdge; b++){
    const double m = relSrc->GetBinContent(b);
    pd->SetBinError(b, m > 0. ? pd->GetBinContent(b)*relSrc->GetBinError(b)/m : 0.);
  }
  return pd;
}
TH1D* unfoldR(const TH2D *R, TH1D *meas, int N, const char *name, TH1D **truth = nullptr){
  const std::vector<double> extE = bExtEdges(rvu::NEdge, rvu::edges);
  TH2D *Re = rebin2DTo(const_cast<TH2D*>(R), extE, Form("%s_Re", name));
  TH1D *U = unfoldOnExt<RooUnfoldResponse, RooUnfoldBayes>(Re, meas, rvu::NEdge, rvu::edges, floorB, N, name, truth);
  delete Re; return U;
}
// data-driven prior at N: fitted k and the tilted response
TH2D* ddResponse(const TH2D *R, TH1D *meas, int N, double &k, const char *name){
  k = fitPriorTilt(R, [&](TH2D *f, TH1D *&t){ return unfoldR(f, meas, N, Form("%s_fit", name), &t); }, fitLo, bPriorFitHi(), 8, false);
  return tiltGenRows(R, k, name);
}
// DATA-LIKE TRUTH WEIGHTS (2026-11-19, user: "the gen should be reweighted not just to 80-200 but for a
// wider range"). Points (log g, log U/T): the reported bins at their centres; with mode "wide" / "wideExtrap"
// also the unfolding's two merged buffer bins [60, 80) and [200, 500] (the analysis-axis split of a merged bin
// carries one ratio, so they are summed back) at their MC-truth-weighted mean pT. Outside the points:
// "narrow" / "wide" freeze the edge value, "wideExtrap" continues with the data's fitted power law (g/100)^-k
// from each edge, g clamped to [40, 500] GeV as closureTiltRows.
TH2D* dataLikeWeights(const TH2D *R, TH1D *U, TH1D *T, double kFit, TString mode, const char *name){
  std::vector<double> lx, ly;
  auto meanPt = [&](double lo, double hi){ double s = 0., sg = 0.;
    for(int iy = 1; iy <= R->GetNbinsY(); iy++){ const double g = R->GetYaxis()->GetBinCenter(iy); if(g < lo || g >= hi) continue;
      double c = 0.; for(int ix = 1; ix <= R->GetNbinsX(); ix++) c += R->GetBinContent(ix, iy); s += c; sg += c*g; }
    return s > 0. ? sg/s : 0.5*(lo + hi); };
  auto merged = [&](double lo, double hi){ double u = 0., t = 0.;
    for(int b = 1; b < rvu::NEdge; b++) if(rvu::edges[b-1] >= lo - 1e-6 && rvu::edges[b] <= hi + 1e-6){ u += U->GetBinContent(b); t += T->GetBinContent(b); }
    if(u > 0. && t > 0.){ lx.push_back(log(meanPt(lo, hi))); ly.push_back(log(u/t)); } };
  const bool wide = mode.BeginsWith("wide");
  if(wide) merged(bUfSplit, bUfHi);
  for(int b = 1; b < rvu::NEdge; b++){ if(!bReportedBin(rvu::edges[b-1], rvu::edges[b])) continue;
    const double u = U->GetBinContent(b), t = T->GetBinContent(b); if(u > 0. && t > 0.){ lx.push_back(log(U->GetBinCenter(b))); ly.push_back(log(u/t)); } }
  if(wide) merged(bOfLo, rvu::edges[rvu::NEdge-1]);
  printf("  data-like weight points (%s):", mode.Data()); for(size_t i = 0; i < lx.size(); i++) printf(" %.0f:%.3f", exp(lx[i]), exp(ly[i] - ly[wide ? 1 : 0])); printf("  (rel. to the 80-90 GeV point)\n");
  TH2D *o = (TH2D*) R->Clone(name); o->SetDirectory(nullptr);
  for(int iy = 1; iy <= o->GetNbinsY(); iy++){
    double g = o->GetYaxis()->GetBinCenter(iy); if(g <= 0.) continue;
    double x = log(g), y;
    if(x <= lx.front()) y = mode == "wideExtrap" ? ly.front() - kFit*(log(TMath::Max(g, 40.)) - lx.front()) : ly.front();
    else if(x >= lx.back()) y = mode == "wideExtrap" ? ly.back() - kFit*(log(TMath::Min(g, 500.)) - lx.back()) : ly.back();
    else { int j = 0; while(lx[j+1] < x) j++; y = ly[j] + (ly[j+1] - ly[j])*(x - lx[j])/(lx[j+1] - lx[j]); }
    const double w = exp(y);
    for(int ix = 0; ix <= o->GetNbinsX()+1; ix++){ o->SetBinContent(ix, iy, o->GetBinContent(ix, iy)*w); o->SetBinError(ix, iy, o->GetBinError(ix, iy)*w); }
  }
  return o;
}
struct Row { double mse = 0., bias2 = 0., var = 0., k = 0.; std::vector<double> r, er, lo, hi; };
Row closeAt(const TH2D *R, TH1D *pd, TH1D *tt, int N, bool dd, const char *tag){
  Row o; TH2D *Ru = dd ? ddResponse(R, pd, N, o.k, Form("Rdd_%s_%d", tag, N)) : (TH2D*) R;
  TH1D *U = unfoldR(Ru, pd, N, Form("U_%s_%d", tag, N));
  int nb = 0;
  for(int b = 1; b < rvu::NEdge; b++){
    if(!bReportedBin(rvu::edges[b-1], rvu::edges[b])) continue;
    const double t = tt->GetBinContent(b), u = U->GetBinContent(b), e = U->GetBinError(b);
    if(t <= 0.) continue;
    o.r.push_back(u/t); o.er.push_back(e/t); o.lo.push_back(rvu::edges[b-1]); o.hi.push_back(rvu::edges[b]);
    o.bias2 += pow(u/t - 1., 2); o.var += pow(e/t, 2); nb++;
  }
  if(nb){ o.bias2 /= nb; o.var /= nb; } o.mse = o.bias2 + o.var;
  if(dd) delete Ru; delete U;
  return o;
}
} // namespace oidd
using namespace oidd;

// dlMode: range of the data-like truth weights, "narrow" (80-200 GeV, the first run), "wide", "wideExtrap"
// (dataLikeWeights above); outputs get "_dl<mode>" unless narrow.
void optimalIterations_bJets_PF_DDprior(TString inTag = "_csvV2_2D7bins_nIterOpt", int nMax = 10, TString dlMode = "narrow"){
  NMax = nMax;
  if(!ptBinGuard(inTag)) return;
  if(dlMode != "narrow" && dlMode != "wide" && dlMode != "wideExtrap"){ printf("ERROR: dlMode %s\n", dlMode.Data()); return; }
  const TString chainPath = Form("%s/rootFiles/BJetPerZ_PFJets/bJetChain_PFJets_PbPb_dedicatedPurity%s.root", base, inTag.Data());
  const TString ppSpecPath = Form("%s/rootFiles/MuTagMuTrigBJetSpectra/Data/bJetSpectrum_PFJets_pp%s.root", base, inTag.Data());
  TString outPath = Form("%s/rootFiles/unfoldTest/optimalIterations_bJets_PF_DDprior%s.root", base, inTag.Data());
  TString figPath = Form("%s/figures/unfoldTest/optimalIterations_bJets_PF_DDprior%s.pdf", base, inTag.Data());
  if(nMax != 10){ outPath.ReplaceAll(".root", Form("_N%d.root", nMax)); figPath.ReplaceAll(".pdf", Form("_N%d.pdf", nMax)); }
  if(dlMode != "narrow"){ outPath.ReplaceAll(".root", "_dl" + dlMode + ".root"); figPath.ReplaceAll(".pdf", "_dl" + dlMode + ".pdf"); }
  setJetCollection("PFJets");
  initPlotStyle();
  TFile *fR = TFile::Open(phRespPath), *fC = TFile::Open(chainPath), *fS = TFile::Open(ppSpecPath);
  for(TFile *f : {fR, fC, fS}) if(!f || f->IsZombie()){ printf("ERROR: an input did not open\n"); return; }
  gSystem->mkdir(gSystem->DirName(outPath), true); gSystem->mkdir(gSystem->DirName(figPath), true);
  TFile *out = TFile::Open(outPath, "RECREATE");

  const char *sysName[5] = {"pp", "0-10%", "10-30%", "30-50%", "50-80%"};
  const char *sysTag[5]  = {"pp", "C1", "C2", "C3", "C4"};
  const char *trTag[2] = {"tilt03", "dataLike"}, *trName[2] = {"truth tilt +0.3", "truth data-like"};
  const char *prTag[2] = {"MC", "DD"}, *prName[2] = {"MC prior", "data-driven prior"};
  TGraph *gM[2][2][5]; int best[2][2][5];
  double kData[5];
  for(int s = 0; s < 5; s++){
    TH2D *R = nullptr; TH1D *rel = nullptr;
    if(s == 0){
      for(const std::string &fn : ppRespFiles){ TFile *f = TFile::Open(Form("%s%s", ppRespDir, fn.c_str())); TH2D *r = nullptr;
        if(f && !f->IsZombie()) f->GetObject(ppRespName, r);
        if(!r){ printf("ERROR: %s missing\n", ppRespName); return; }
        if(!R){ R = (TH2D*) r->Clone("Rpp"); R->SetDirectory(nullptr); } else R->Add(r); }
      TH1D *h = nullptr; fS->GetObject("h_bJetPt", h); if(h) rel = toEdges(h, true, "meas_pp");
    } else {
      TH2D *r = nullptr; fR->GetObject(Form(phRespMuTagFmt, s), r);
      if(!r){ printf("ERROR: response missing for %s\n", sysTag[s]); return; }
      R = (TH2D*) r->Clone(Form("R_%s", sysTag[s])); R->SetDirectory(nullptr);
      TH1D *h = nullptr; fC->GetObject(Form("bJetPt_meas_%s", sysTag[s]), h); if(h) rel = toEdges(h, false, Form("meas_%s", sysTag[s]));
    }
    if(!R || !rel){ printf("ERROR: inputs missing for %s\n", sysTag[s]); return; }
    clipResponseOutliers(R, 100., false, sysTag[s]);
    { TH2D *sm = jerSmear::nominal(R, Form("%s_jerNom", R->GetName())); delete R; R = sm; }

    // the data with the data-driven prior at nRefDL -> data-like truth weights (reported bins only)
    TH2D *Rd = ddResponse(R, rel, nRefDL, kData[s], Form("Rdata_%s", sysTag[s]));
    TH1D *Ud = unfoldR(Rd, rel, nRefDL, Form("Udata_%s", sysTag[s]));
    TH1D *tMC = rvu::genOnEdges(R, Form("tMC_%s", sysTag[s]));
    TH2D *PDL = dataLikeWeights(R, Ud, tMC, kData[s], dlMode, Form("PDL_%s", sysTag[s]));
    for(int b = 1; b < rvu::NEdge; b++) if(!bReportedBin(rvu::edges[b-1], rvu::edges[b])){ Ud->SetBinContent(b, 0.); Ud->SetBinError(b, 0.); }
    printf("\n===== %s =====  data-driven prior on the data at N = %d: k = %.3f (weight (g/100)^%+.3f); unfolded data / MC truth (norm. to 80-90 GeV):", sysName[s], nRefDL, kData[s], -kData[s]);
    { int b0 = 0; for(int b = 1; b < rvu::NEdge; b++) if(Ud->GetBinContent(b) > 0. && !b0) b0 = b;
      for(int b = 1; b < rvu::NEdge; b++) if(Ud->GetBinContent(b) > 0.) printf(" %.2f", (Ud->GetBinContent(b)/tMC->GetBinContent(b))/(Ud->GetBinContent(b0)/tMC->GetBinContent(b0))); }
    printf("\n");

    TH2D *P[2] = {closureTiltRows(R, kClosure, Form("P03_%s", sysTag[s])), PDL};
    for(int t = 0; t < 2; t++){
      TH1D *pd = pseudoMeas(P[t], rel, Form("pd_%s_%s", trTag[t], sysTag[s])), *tt = rvu::genOnEdges(P[t], Form("tt_%s_%s", trTag[t], sysTag[s]));
      for(int p = 0; p < 2; p++){
        const char *tag = Form("%s_%s_%s", trTag[t], prTag[p], sysTag[s]);
        gM[t][p][s] = new TGraph(); TGraph *gB = new TGraph(), *gV = new TGraph();
        std::vector<double> mse; std::vector<Row> rows; int nMin = 1; double mMin = 1e9;
        printf("  -- %s, %s\n", trName[t], prName[p]);
        for(int N = 1; N <= NMax; N++){
          Row r = closeAt(R, pd, tt, N, p == 1, tag);
          gM[t][p][s]->SetPoint(N-1, N, r.mse); gB->SetPoint(N-1, N, r.bias2); gV->SetPoint(N-1, N, r.var);
          printf("    N = %2d  MSE %.5f (bias^2 %.5f, var %.5f)%s |", N, r.mse, r.bias2, r.var, p == 1 ? Form(" k %.2f", r.k) : "");
          for(size_t i = 0; i < r.r.size(); i++) printf(" %.3f", r.r[i]);
          printf("\n");
          if(r.mse < mMin){ mMin = r.mse; nMin = N; }
          mse.push_back(r.mse); rows.push_back(r);
        }
        best[t][p][s] = plateauN(mse);
        const Row &rb = rows[best[t][p][s] - 1];
        double dmax = 0., emax = 0.; for(size_t i = 0; i < rb.r.size(); i++){ dmax = TMath::Max(dmax, fabs(rb.r[i] - 1.)); emax = TMath::Max(emax, rb.er[i]); }
        printf("    -> N_opt = %d (5%% plateau; minimum at %d): largest |u/t - 1| %.1f%%, stat. up to %.1f%%\n", best[t][p][s], nMin, 100.*dmax, 100.*emax);
        std::vector<double> e(rb.lo); if(!rb.hi.empty()) e.push_back(rb.hi.back());
        TH1D *h = new TH1D(Form("h_uOverT_%s", tag), Form("%s, %s, %s;p_{T};unfolded / truth, N_opt = %d", sysName[s], trName[t], prName[p], best[t][p][s]), (int) rb.r.size(), e.data());
        for(size_t i = 0; i < rb.r.size(); i++){ h->SetBinContent(i+1, rb.r[i]); h->SetBinError(i+1, rb.er[i]); }
        out->cd(); h->Write(); gM[t][p][s]->Write(Form("g_mse_%s", tag)); gB->Write(Form("g_bias2_%s", tag)); gV->Write(Form("g_var_%s", tag));
      }
      delete pd; delete tt;
    }
    delete P[0]; delete P[1]; delete Rd; delete Ud; delete tMC; delete R;
  }
  out->cd();
  for(int t = 0; t < 2; t++) for(int p = 0; p < 2; p++){ TVectorD v(5); for(int s = 0; s < 5; s++) v[s] = best[t][p][s]; v.Write(Form("optimalN_%s_%s", trTag[t], prTag[p])); }
  { TVectorD v(5); for(int s = 0; s < 5; s++) v[s] = kData[s]; v.Write("priorTilt_data"); }
  out->Close();
  printf("\nN_opt (5%% plateau), pp / 0-10 / 10-30 / 30-50 / 50-80%%:\n");
  for(int t = 0; t < 2; t++) for(int p = 0; p < 2; p++)
    printf("  %-16s %-18s %d / %d / %d / %d / %d\n", trName[t], prName[p], best[t][p][0], best[t][p][1], best[t][p][2], best[t][p][3], best[t][p][4]);

  // figure: MSE vs N, rows = truth, columns = pp then peripheral to central, MC vs DD prior
  const int ord[5] = {0, 4, 3, 2, 1};
  TCanvas *cv = new TCanvas("coidd", "", 5*380, 2*360); cv->Divide(5, 2, 0.001, 0.001);
  for(int t = 0; t < 2; t++) for(int q = 0; q < 5; q++){
    const int s = ord[q];
    cv->cd(5*t + q + 1); gPad->SetLeftMargin(0.18); gPad->SetRightMargin(0.03); gPad->SetBottomMargin(0.14); gPad->SetTopMargin(0.10);
    double ymax = 0.; for(int p = 0; p < 2; p++) for(int i = 0; i < gM[t][p][s]->GetN(); i++) ymax = std::max(ymax, gM[t][p][s]->GetY()[i]);
    TH1F *fr = gPad->DrawFrame(0.5, 0., NMax + 0.5, 1.3*ymax);
    fr->GetXaxis()->SetTitle("Bayes iterations #it{N}"); fr->GetYaxis()->SetTitle("MSE, mean over 80-200 GeV");
    fr->GetXaxis()->SetTitleSize(0.055); fr->GetYaxis()->SetTitleSize(0.055); fr->GetYaxis()->SetTitleOffset(1.5);
    auto st = [](TGraph *g, const char *hex, int m){ int c = TColor::GetColor(hex); g->SetLineColor(c); g->SetMarkerColor(c); g->SetMarkerStyle(m); g->SetLineWidth(2); g->SetMarkerSize(1.3); };
    st(gM[t][0][s], hexData, markFilledCircle); st(gM[t][1][s], okabeHex[5], markOpenSquare);
    gM[t][0][s]->Draw("LP same"); gM[t][1][s]->Draw("LP same");
    if(q == 0){ TLegend *lg = makeLegend(0.40, 0.68, 0.95, 0.86, 0.050);
      lg->AddEntry(gM[t][0][s], Form("MC prior"), "lp"); lg->AddEntry(gM[t][1][s], "data-driven prior", "lp"); lg->Draw(); }
    TLatex la; la.SetNDC(); la.SetTextFont(42); la.SetTextSize(0.050);
    la.DrawLatex(0.20, 0.92, Form("%s, %s: #it{N}_{opt} %d / %d", sysName[s], t == 0 ? "tilt +0.3" : "data-like", best[t][0][s], best[t][1][s]));
  }
  savePdfTight(cv, figPath.Data()); delete cv;
  printf("wrote %s and %s\n", outPath.Data(), figPath.Data());
}
