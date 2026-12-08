// "Reverse unfolding" of the PbPb muon-tagged b-jet spectrum, PF chain
// (2026-10-08): reweight the PYTHIA+HYDJET response so that its RECO side
// matches the PbPb b-jet data (muon-tagged spectrum x template-fit purity), and
// take the gen side of the reweighted response as the truth. An alternative to
// the Bayes unfolding of bJetChain_caloJets_PbPb.C("dedicated","PFJets",""),
// whose extended truth bins (gen < 50, reco below the 70 GeV floor) are badly
// constrained in central events.
//
// Method, per class:
//   rho(r)   = meas(r) / MC reco(r) on the analysis bins with low edge >= floor
//              (70-80 ... 200-300 GeV), meas = the chain's bJetPt_meas_<cls>
//   w(r)     = smooth fit of rho (power law in r, or quadratic in log r),
//              evaluated at each 5 GeV reco column of the FINE response
//   truth(g) = sum_r M(r, g) w(r) over ALL reco columns, 20-500 GeV
// The scan-level version of this is the response scan's doBJetSpectraReweightToData
// (PYTHIAHYDJET_scan_response.C: a per-jet weight on the matched reco pT, applied
// to the matched-pair fills only). Since that weight depends on reco pT alone,
// scaling the filled matrix's reco columns is the same thing up to the variation
// of w inside one 5 GeV column, so no rescan is needed.
//
// WHAT IS AND ISN'T NEW. Above the floor, sum_r M(r,g) rho(r) is exactly one
// Bayes iteration with the MC prior (P(g|r) = M(r,g) / M_reco(r)); this macro
// checks that numerically ("N=1 identity"). Bayes N=1 then divides by the MC
// efficiency eps(g) = (reco above floor) / (all reco), i.e. it assumes the reco
// below the floor carries the MC prior. Here those columns get w extrapolated
// from above the floor instead. So the method differs from Bayes N=1 only in the
// below-floor (underflow) treatment and in smoothing rho, and like N=1 it keeps
// the MC gen shape inside each reco column (the closure below measures that bias).
// The below-floor treatment is varied: "extrap" (fit continued down to 20 GeV),
// "freeze" (w held at its 70 GeV value), and the binned rho with the 1/eps
// treatment (= Bayes N=1, MC prior).
//
// Downstream corrections (muon efficiency, tag frequency, N_Z, bin width) are
// bin-by-bin factors on the unfolded counts, so the reverse-unfolded b jets per
// Z are the chain's bJetsPerZ_<cls> x truth / bJetPt_unf_<cls>, and the PbPb/pp
// ratio likewise (pp unchanged: still the pp Bayes chain).
// Stat. errors: meas errors through the binned weights, sqrt(sum_r (M(r,g)/M_reco(r))^2 var meas(r)),
// fit correlations ignored. (A weight-fit-covariance version was tried 2026-10-08 and
// reverted at the user's request: it was not monotonic in jet pT.)
//
// Inputs: the chain output rootFiles/BJetPerZ_PFJets/bJetChain_PFJets_PbPb_dedicatedPurity.root
// (run the chain first) and the PFJets response (jetCollectionInputs.h).
// Outputs: rootFiles/BJetPerZ_PFJets/reverseUnfold_PFJets_PbPb.root,
//          figures/fullChain_PF_MBcaloMatched/12_reverseUnfold/*.pdf
//
// Usage, from src/calculateBJetsPerZ/:
//   root -l -b -q -e 'gSystem->Load("/home/clayton/Programs/RooUnfold/build/libRooUnfold.so");
//                     gInterpreter->AddIncludePath("/home/clayton/Programs/RooUnfold/build");' 'reverseUnfoldReweight_PF_PbPb.C("pow")'
// fitForm: "pow"  w = A (r/100)^s         (nominal)
//          "pow2" w = A (r/100)^(s + t log(r/100))
#include "../../headers/functions/jetCollectionInputs.h"
#include "../../headers/plotting/coarseCent.h"
#include "../../headers/plotting/plotStyle.h"
#include "../../headers/functions/dataDrivenPrior.h"   // tiltGenRows, for the closure
#include "TVectorD.h"
#include "TGraphErrors.h"
#include "TF1.h"
#include "TBox.h"
#include "TLine.h"
#include <functional>
#if !(defined(__CINT__) || defined(__CLING__)) || defined(__ACLIC__)
#include "RooUnfoldResponse.h"
#include "RooUnfoldBayes.h"
#endif
#include "../../headers/functions/bJetUnfoldExt.h"
#include "../../headers/functions/clipResponseOutliers.h"

#include "../../headers/functions/reverseUnfoldReweightCore.h"   // namespace rvu: the helpers

// writeWeightHeader: also write headers/fitParameters/leadMuTagEventWeight_PYTHIAHYDJET_PF.h,
// the per-class reco weight (the rho fit, normalized to 1 at 100 GeV) that
// PYTHIAHYDJET_scan_response.C applies as an EVENT weight on the leading
// muon-tagged reco jet (config_PYTHIAHYDJET.h: doLeadMuTagEventReweight)
// scanFile: a response scan run WITH the event weight (doLeadMuTagEventReweight,
// file name _leadMuTagEventReweight). Its muon-tagged b matrix (scanMatFmt, nominal
// classes or ultraFine slices summed) is scaled by one number per class so its reco
// above the floor matches meas; truth = its gen projection, from 20 GeV. Printed:
// the residual meas / reweighted reco per reco bin (should be ~1 if the event
// weight did its job; if not, refit and rescan), truth / Bayes and PbPb/pp.
// cent "ATLAS" (2026-10-15): the ATLAS classes 0-20 / 20-50 / 50-80 / 0-80% of
// bJetChain_caloJets_PbPb.C(...,"ATLAS"): its _ATLASCent chain output, the nominal-class
// response MIXED as the chain does (coarseCent.h nominalMix), outputs and figures
// _ATLASCent; an ultraFine scanFile is summed over the ATLAS slices exactly. The
// weight header is never written in this mode (the scan indexes nominal classes).
void reverseUnfoldReweight_PF_PbPb(const char *fitForm = "pow", bool writeWeightHeader = false, const char *scanFile = "",
                                   const char *scanMatFmt = "h_matchedRecoJetPt_genJetPt_bJets_C%d_muTagged", TString cent = ""){
  setJetCollection("PFJets");
  if(cent != "" && cent != "ATLAS"){ printf("ERROR: cent is \"\" or ATLAS\n"); return; }
  const bool atlas = cent == "ATLAS";
  if(atlas && writeWeightHeader){ printf("ERROR: no weight header in the ATLAS-class mode\n"); return; }
  const TString cTag = atlas ? "_ATLASCent" : "";
  const char *base = "/home/clayton/Analysis/code/bJetRaaAnalysis";
  const TString chainPath = Form("%s/rootFiles/BJetPerZ_PFJets/bJetChain_PFJets_PbPb_dedicatedPurity%s.root", base, cTag.Data());
  const TString outPath   = Form("%s/rootFiles/BJetPerZ_PFJets/reverseUnfold_PFJets_PbPb%s%s.root", base, TString(fitForm) == "pow" ? "" : Form("_%s", fitForm), cTag.Data());
  const TString figDir    = Form("%s/figures/fullChain_PF_MBcaloMatched/12_reverseUnfold/", base);
  const TString figTag    = (TString(fitForm) == "pow" ? TString("") : TString(Form("_%s", fitForm))) + cTag;
  if(atlas){ TFile *fZ = TFile::Open(dataPathPbPb); if(!fZ || fZ->IsZombie() || !setCoarseSchemeATLAS(fZ)) return; }
  initPlotStyle(); gSystem->mkdir(figDir, true);
  TFile *fC = TFile::Open(chainPath), *fR = TFile::Open(phRespPath);
  if(!fC || fC->IsZombie()){ printf("ERROR: %s did not open -- run bJetChain_caloJets_PbPb.C(\"dedicated\",\"PFJets\",\"\")\n", chainPath.Data()); return; }
  if(!fR || fR->IsZombie()){ printf("ERROR: response %s did not open\n", phRespPath); return; }
  printf("chain    %s\nresponse %s\nfit form %s, rho fitted on reco %.0f-%.0f GeV\n", gSystem->BaseName(chainPath), gSystem->BaseName(phRespPath), fitForm, recoFloor, fitHi);
  TFile *out = TFile::Open(outPath, "RECREATE");
  TH1D *ppB = nullptr; fC->GetObject("bJetsPerZ_pp", ppB);

  TH1D *rhoDraw[4], *rTU[4][4], *rz[4][4] = {{nullptr}}, *clo[4][NClo][3];
  TFile *fS = nullptr;
  if(TString(scanFile) != ""){ fS = TFile::Open(scanFile); if(!fS || fS->IsZombie()){ printf("ERROR: %s did not open\n", scanFile); return; }
    if(!TString(scanFile).Contains("leadMuTagEventReweight")) printf("WARNING: %s does not carry _leadMuTagEventReweight in its name\n", scanFile);
    printf("event-weighted response scan: %s\n", gSystem->BaseName(scanFile)); }
  const bool scanUltra = fS && TString(scanFile).Contains("ultraFineCentBins");
  TF1 *fnDraw[4];
  for(int ci = 0; ci < 4; ci++){
    const char *c = cls[ci+1];
    printf("\n===== PbPb %s =====\n", coarseLabel[ci]);
    TH1D *meas = nullptr, *Unom = nullptr, *bpz = nullptr, *rpp = nullptr;
    fC->GetObject(Form("bJetPt_meas_%s", c), meas); fC->GetObject(Form("bJetPt_unf_%s", c), Unom);
    fC->GetObject(Form("bJetsPerZ_%s", c), bpz);    fC->GetObject(Form("r_b_PbPbOverPP_%s", c), rpp);
    if(!meas || !Unom || !bpz){ printf("ERROR: chain histograms missing for %s\n", c); return; }
    TH2D *R0 = nullptr;
    if(atlas) R0 = nominalMix<TH2D>(fR, phRespMuTagFmt, ci, "R0mix");   // as the chain's ATLAS mode
    else fR->GetObject(Form(phRespMuTagFmt, ci + 1), R0);
    if(!R0){ printf("ERROR: response missing for %s\n", c); return; }
    R0 = (TH2D*) R0->Clone(Form("R0_%s", c)); R0->SetDirectory(nullptr);
    clipResponseOutliers(R0, 100., false, c);   // as the chain

    // nominal (extrap) and the freeze variant
    RU nom = reverseUnfold(R0, meas, fitForm, "extrap", c);
    RU frz = reverseUnfold(R0, meas, fitForm, "freeze", Form("%s_freeze", c));
    TH1D *n1 = binnedOverEps(R0, meas, Form("truthBinnedOverEps_%s", c));
    GF gf = genFit(R0, meas, fitForm, c);
    // the N=1 identity: Bayes N=1 with the MC prior on the same extended axes
    { const std::vector<double> e = bExtEdges(NEdge, edges);
      TH2D *Re = rebin2DTo(R0, e, "idRe");
      TH1D *b1 = unfoldOnExt<RooUnfoldResponse, RooUnfoldBayes>(Re, meas, NEdge, edges, recoFloor, 1, "idB1");
      double dmax = 0.; for(int b = 1; b < NEdge; b++) if(b1->GetBinContent(b) > 0.) dmax = std::max(dmax, fabs(n1->GetBinContent(b)/b1->GetBinContent(b) - 1.));
      printf("  N=1 identity: binned rho / eps(g) vs RooUnfoldBayes N=1 (MC prior), max |ratio - 1| = %.2e\n", dmax);
      delete Re; delete b1; }

    printf("  rho = meas / MC reco:"); for(int b = 1; b < NEdge; b++) if(nom.rho->GetBinContent(b) > 0.) printf("  %3.0f-%3.0f %.3g", edges[b-1], edges[b], nom.rho->GetBinContent(b)); printf("\n");
    printf("  fit: A = %.3g, s = %+.3f%s, chi2/ndf = %.1f/%d\n", nom.fn->GetParameter(0), nom.fn->GetParameter(1),
           TString(fitForm) == "pow2" ? Form(", t = %+.3f", nom.fn->GetParameter(2)) : "", nom.fn->GetChisquare(), nom.fn->GetNDF());
    printf("  genFit: gen rows x A (g/100)^-(k + t log(g/100)), k = %.3f +- %.3f, t = %.2f, chi2/ndf = %.1f/%d\n", gf.k, gf.ek, gf.t, gf.chi2, gf.ndf);
    printf("  truth / Bayes nominal (N=%d, data-driven prior); share of the reverse truth from reco < floor:\n", nIterChain[ci]);
    printf("    pT bin   reverse(extrap)  freeze  binned/eps(=N1)  genFit           below-floor share\n");
    for(int b = 1; b < NEdge; b++){ if(edges[b-1] < ptReportMin - 1e-6) continue; double u = Unom->GetBinContent(b); if(u <= 0.) continue;
      printf("    %3.0f-%3.0f   %.3f +- %.3f  %.3f   %.3f            %.3f +- %.3f    %.2f\n", edges[b-1], edges[b], nom.T->GetBinContent(b)/u, nom.T->GetBinError(b)/u,
             frz.T->GetBinContent(b)/u, n1->GetBinContent(b)/u, gf.T->GetBinContent(b)/u, gf.T->GetBinError(b)/u, nom.T->GetBinContent(b) > 0. ? nom.Tbelow->GetBinContent(b)/nom.T->GetBinContent(b) : 0.); }

    // b jets per Z and PbPb/pp: chain's x truth / U (bin-by-bin corrections)
    auto rescale = [&](TH1D *src, TH1D *T, const char *nm, bool withPP){
      if(!src) return (TH1D*) nullptr;
      TH1D *o = (TH1D*) src->Clone(nm); o->SetDirectory(nullptr);
      for(int b = 1; b < NEdge; b++){
        double u = Unom->GetBinContent(b), t = T->GetBinContent(b), et = t > 0. ? T->GetBinError(b)/t : 0., sc = u > 0. ? t/u : 0.;
        double eP = withPP && ppB && ppB->GetBinContent(b) > 0. ? ppB->GetBinError(b)/ppB->GetBinContent(b) : 0.;
        o->SetBinContent(b, src->GetBinContent(b)*sc); o->SetBinError(b, src->GetBinContent(b)*sc*std::hypot(et, eP));
      }
      return o; };
    TH1D *bpzRW = rescale(bpz, nom.T, Form("bJetsPerZ_reverse_%s", c), false), *rppRW = rescale(rpp, nom.T, Form("r_b_PbPbOverPP_reverse_%s", c), true);
    TH1D *bpzGF = rescale(bpz, gf.T, Form("bJetsPerZ_genFit_%s", c), false),  *rppGF = rescale(rpp, gf.T, Form("r_b_PbPbOverPP_genFit_%s", c), true);
    if(rppRW){ printf("  b jets per Z, PbPb/pp:  pT bin   Bayes nominal    reverse          genFit\n");
      for(int b = 1; b < NEdge; b++) if(edges[b-1] >= ptReportMin - 1e-6 && rpp->GetBinContent(b) > 0.)
        printf("                          %3.0f-%3.0f  %.3f +- %.3f   %.3f +- %.3f   %.3f +- %.3f\n", edges[b-1], edges[b], rpp->GetBinContent(b), rpp->GetBinError(b),
               rppRW->GetBinContent(b), rppRW->GetBinError(b), rppGF->GetBinContent(b), rppGF->GetBinError(b)); }

    // closure: pseudo-data = reco of the gen-tilted response, unfolded with the untilted one
    const std::vector<double> e = bExtEdges(NEdge, edges);
    TH2D *Re0 = rebin2DTo(R0, e, Form("Re0_%s", c));
    for(int k = 0; k < NClo; k++){
      const bool dl = k == NClo - 1;
      TH1D *tMC = dl ? genOnEdges(R0, "tMCtmp") : nullptr;
      TH2D *Rt = dl ? dataLikeTilt(R0, Unom, tMC, Form("Rtilt_%s_%d", c, k)) : curvedTilt(R0, cloK[k], cloT[k], Form("Rtilt_%s_%d", c, k));
      delete tMC;
      TH1D *pd = recoOnEdges(Rt, Form("pseudo_%s_%d", c, k)), *tt = genOnEdges(Rt, Form("pseudoTruth_%s_%d", c, k));
      for(int b = 1; b < NEdge; b++){ double m = meas->GetBinContent(b); pd->SetBinError(b, m > 0. ? pd->GetBinContent(b)*meas->GetBinError(b)/m : 0.); }   // data's relative errors
      RU cu = reverseUnfold(R0, pd, fitForm, "extrap", Form("%s_clo%d", c, k));
      GF cg = genFit(R0, pd, fitForm, Form("%s_clo%d", c, k));
      TH1D *cb = unfoldOnExt<RooUnfoldResponse, RooUnfoldBayes>(Re0, pd, NEdge, edges, recoFloor, nIterChain[ci], Form("cloB_%s_%d", c, k));
      const char *tn = dl ? "dataLike" : Form("k%.1f_t%.1f", cloK[k], cloT[k]);
      clo[ci][k][0] = ratioH(cu.T, tt, Form("closure_reverse_%s_%s", c, tn));
      clo[ci][k][1] = ratioH(cg.T, tt, Form("closure_genFit_%s_%s", c, tn));
      clo[ci][k][2] = ratioH(cb, tt, Form("closure_bayesN%d_%s_%s", nIterChain[ci], c, tn));
      if(dl) printf("  closure, data-like gen shape (chain unfolded / MC truth): unfolded / truth   reverse | genFit | Bayes N=%d (MC prior)\n", nIterChain[ci]);
      else   printf("  closure, gen x (g/100)^-(%.1f + %.1f log(g/100)): unfolded / truth   reverse | genFit | Bayes N=%d (MC prior)\n", cloK[k], cloT[k], nIterChain[ci]);
      for(int b = 1; b < NEdge; b++) if(edges[b-1] >= ptReportMin - 1e-6 && edges[b] <= fitHi + 1e-6)
        printf("    %3.0f-%3.0f   %.3f | %.3f | %.3f\n", edges[b-1], edges[b], clo[ci][k][0]->GetBinContent(b), clo[ci][k][1]->GetBinContent(b), clo[ci][k][2]->GetBinContent(b));
      out->cd(); for(int m = 0; m < 3; m++) clo[ci][k][m]->Write();
      delete Rt; delete pd; delete tt; delete cb; delete cg.T;
    }
    delete Re0;

    out->cd();
    nom.rho->Write(Form("rho_%s", c)); nom.fn->Write(Form("wFit_%s", c));
    nom.T->Write(Form("bJetPt_reverse_%s", c)); frz.T->Write(Form("bJetPt_reverseFreeze_%s", c)); n1->Write();
    nom.Tbelow->Write(Form("bJetPt_reverseBelowFloor_%s", c));
    gf.T->Write(Form("bJetPt_genFit_%s", c));
    { TVectorD v(4); v[0] = gf.A; v[1] = gf.k; v[2] = gf.t; v[3] = gf.ek; v.Write(Form("genFitPars_%s", c)); }
    bpzRW->Write(); bpzGF->Write(); if(rppRW){ rppRW->Write(); rppGF->Write(); }

    rhoDraw[ci] = nom.rho; fnDraw[ci] = nom.fn;
    rTU[ci][0] = ratioH(nom.T, Unom, Form("rTU_%s", c)); rTU[ci][1] = ratioH(frz.T, Unom, Form("rTUf_%s", c)); rTU[ci][2] = ratioH(n1, Unom, Form("rTU1_%s", c));
    rTU[ci][3] = ratioH(gf.T, Unom, Form("rTUg_%s", c));
    rz[ci][0] = rpp; rz[ci][1] = rppRW; rz[ci][2] = rppGF;

    // the rescan with the event weight
    if(fS){
      TH2D *S = nullptr;
      for(int si = scanUltra ? coarseSliceLo[ci] : ci + 1; si <= (scanUltra ? coarseSliceHi[ci] : ci + 1); si++){
        TH2D *h = nullptr; fS->GetObject(Form(scanMatFmt, si), h);
        if(!h){ printf("ERROR: %s missing in the scan file\n", Form(scanMatFmt, si)); return; }
        if(!S){ S = (TH2D*) h->Clone(Form("scanResp_%s", c)); S->SetDirectory(nullptr); } else S->Add(h);
      }
      clipResponseOutliers(S, 100., false, c);
      TH1D *sr = recoOnEdges(S, Form("scanReco_%s", c));
      double num = 0., den = 0.;
      for(int b = 1; b < NEdge; b++) if(edges[b-1] >= recoFloor - 1e-6 && edges[b] <= fitHi + 1e-6){ num += meas->GetBinContent(b); den += sr->GetBinContent(b); }
      const double sc = den > 0. ? num/den : 0.;
      S->Scale(sc); sr->Scale(sc);
      printf("  event-weighted rescan: residual meas / reweighted reco (one scale per class, %.0f-%.0f GeV):", recoFloor, fitHi);
      for(int b = 1; b < NEdge; b++) if(sr->GetBinContent(b) > 0.) printf("  %3.0f-%3.0f %.3f", edges[b-1], edges[b], meas->GetBinContent(b)/sr->GetBinContent(b));
      printf("\n");
      TH1D *TS = genOnEdges(S, Form("truthScan_%s", c));
      // stat.: the meas errors through the rescan's own reco -> gen mapping
      TH1D *Ms = recoOnEdges(S, "MsTmp"); setTruthErrors(TS, S, Ms, meas); delete Ms;
      TH1D *rppS = rescale(rpp, TS, Form("r_b_PbPbOverPP_scanWeighted_%s", c), true);
      TH1D *bpzS = rescale(bpz, TS, Form("bJetsPerZ_scanWeighted_%s", c), false);
      printf("  event-weighted rescan: truth / Bayes nominal and PbPb/pp:\n");
      for(int b = 1; b < NEdge; b++) if(edges[b-1] >= ptReportMin - 1e-6 && Unom->GetBinContent(b) > 0.)
        printf("    %3.0f-%3.0f   %.3f +- %.3f    PbPb/pp %.3f +- %.3f\n", edges[b-1], edges[b], TS->GetBinContent(b)/Unom->GetBinContent(b), TS->GetBinError(b)/Unom->GetBinContent(b),
               rppS ? rppS->GetBinContent(b) : -1., rppS ? rppS->GetBinError(b) : 0.);
      out->cd(); TS->Write(Form("bJetPt_scanWeighted_%s", c)); bpzS->Write(); if(rppS) rppS->Write();
      TH1D *resid = (TH1D*) meas->Clone(Form("scanRecoResidual_%s", c)); resid->Divide(sr); resid->Write();
      rz[ci][3] = rppS;
      delete S; delete sr;
    }
  }
  if(writeWeightHeader){
    const TString hp = Form("%s/headers/fitParameters/leadMuTagEventWeight_PYTHIAHYDJET_PF.h", base);
    FILE *fh = fopen(hp.Data(), "w");
    TDatime now;
    fprintf(fh, "#pragma once\n");
    fprintf(fh, "// Event weight for the PYTHIA+HYDJET response scan's \"reverse unfolding\"\n");
    fprintf(fh, "// (PYTHIAHYDJET_scan_response.C, config_PYTHIAHYDJET.h: doLeadMuTagEventReweight).\n");
    fprintf(fh, "// GENERATED by src/calculateBJetsPerZ/reverseUnfoldReweight_PF_PbPb.C(\"%s\", true)\n", fitForm);
    fprintf(fh, "// on %d-%d-%d -- do not edit by hand, rerun the macro.\n//\n", now.GetYear(), now.GetMonth(), now.GetDay());
    fprintf(fh, "// w(pT) = (pT/100)^(s + t ln(pT/100)): the per-jet PbPb b data / MC reco ratio\n");
    fprintf(fh, "// (meas = muon-tagged x purity, PF chain) fitted on reco %.0f-%.0f GeV, normalized\n", recoFloor, fitHi);
    fprintf(fh, "// to 1 at 100 GeV (the scan's absolute normalization is not the fit's: the\n");
    fprintf(fh, "// consumer rescales the reweighted response so its reco matches the data).\n");
    fprintf(fh, "// pT is clamped to [%.0f, %.0f]: below %.0f GeV the weight is the fit EXTRAPOLATED.\n", leadEWPtLo, fitHi, recoFloor);
    fprintf(fh, "// Fitted against the response %s\n", gSystem->BaseName(phRespPath));
    fprintf(fh, "// (jet-branch muon tag); check the rescan's reweighted reco against the data and\n// iterate if it does not match.\n");
    fprintf(fh, "#include <cmath>\n#include <algorithm>\n");
    fprintf(fh, "const double leadMuTagEW_s[5] = {0.");
    for(int ci = 0; ci < 4; ci++) fprintf(fh, ", %.6f", fnDraw[ci]->GetParameter(1));
    fprintf(fh, "};   // index = nominal class (1 = 0-10%% ... 4 = 50-80%%)\nconst double leadMuTagEW_t[5] = {0.");
    for(int ci = 0; ci < 4; ci++) fprintf(fh, ", %.6f", TString(fitForm) == "pow2" ? fnDraw[ci]->GetParameter(2) : 0.);
    fprintf(fh, "};\nconst double leadMuTagEW_ptLo = %.1f, leadMuTagEW_ptHi = %.1f;\n", leadEWPtLo, fitHi);
    fprintf(fh, "inline double leadMuTagEventWeight(int nominalClass, double pt){\n");
    fprintf(fh, "  if(nominalClass < 1 || nominalClass > 4 || pt <= 0.) return 1.;\n");
    fprintf(fh, "  const double l = std::log(std::min(leadMuTagEW_ptHi, std::max(leadMuTagEW_ptLo, pt))/100.);\n");
    fprintf(fh, "  return std::exp((leadMuTagEW_s[nominalClass] + leadMuTagEW_t[nominalClass]*l)*l);\n}\n");
    fclose(fh);
    printf("wrote %s\n", hp.Data());
  }
  { TNamed m("method", Form("reco columns x fitted data/MC (%s, reco %.0f-%.0f), below-floor extrapolated; truth = gen projection", fitForm, recoFloor, fitHi)); out->cd(); m.Write();
    TNamed r("response", phRespPath); r.Write(); TNamed ch("chain", chainPath.Data()); ch.Write(); }
  out->Close();

  // ---- figures
  const int mk[4] = {markFilledCircle, markFilledSquare, markFilledDiamond, markCross};
  auto panelFrame = [&](double x0, double x1, double y0, double y1, const char *xt, const char *yt){
    gPad->SetLeftMargin(0.15); gPad->SetRightMargin(0.03); gPad->SetTopMargin(0.08); gPad->SetBottomMargin(0.13);
    TH1F *fr = gPad->DrawFrame(x0, y0, x1, y1); fr->GetXaxis()->SetTitle(xt); fr->GetYaxis()->SetTitle(yt);
    fr->GetXaxis()->SetTitleSize(0.05); fr->GetYaxis()->SetTitleSize(0.05); fr->GetXaxis()->SetLabelSize(0.045); fr->GetYaxis()->SetLabelSize(0.045); fr->GetYaxis()->SetTitleOffset(1.35);
    return fr; };
  auto unity = [&](double x0, double x1){ TLine *l = new TLine(x0, 1., x1, 1.); l->SetLineStyle(7); l->SetLineColor(kGray+2); l->Draw(); };
  auto head = [&](const char *s){ TLatex la; la.SetNDC(); la.SetTextFont(42); la.SetTextSize(0.05); la.DrawLatex(0.18, 0.935, s); };

  // 1. reco weight: rho and the fit, normalized to the fit at 100 GeV; extrapolation below the floor dashed
  { TCanvas *cv = new TCanvas("cw", "", 1040, 920); cv->Divide(2, 2, 0.001, 0.001);
    for(int ci = 0; ci < 4; ci++){ cv->cd(ci + 1);
      const double n100 = fnDraw[ci]->Eval(100.);
      TH1D *h = (TH1D*) rhoDraw[ci]->Clone(); h->SetDirectory(nullptr); h->Scale(1./n100);
      double ymax = 0.; for(int b = 1; b < NEdge; b++) ymax = std::max(ymax, h->GetBinContent(b) + h->GetBinError(b));
      ymax = std::min(3., std::max(ymax, fnDraw[ci]->Eval(20.)/n100));
      panelFrame(20., 300., 0., 1.2*ymax, "reco #it{p}_{T}^{jet} [GeV]", "data / MC reco (fit at 100 GeV = 1)");
      TBox *bx = new TBox(20., 0., recoFloor, 1.2*ymax); bx->SetFillColorAlpha(kGray, 0.35); bx->Draw();
      for(int b = 1; b < NEdge; b++) if(h->GetBinContent(b) <= 0.){ h->SetBinContent(b, -999.); h->SetBinError(b, 0.); }
      styleH(h, hexData, markFilledCircle, 1.1); h->Draw("E1 X0 same");
      TF1 *fs = (TF1*) fnDraw[ci]->Clone(); fs->SetParameter(0, fs->GetParameter(0)/n100);
      TF1 *in = (TF1*) fs->Clone(); in->SetRange(recoFloor, fitHi); in->SetLineColor(TColor::GetColor(hexCorrected)); in->SetLineWidth(3); in->Draw("same");
      TF1 *ex = (TF1*) fs->Clone(); ex->SetRange(20., recoFloor); ex->SetLineColor(TColor::GetColor(hexCorrected)); ex->SetLineWidth(3); ex->SetLineStyle(2); ex->Draw("same");
      head(Form("PbPb %s, PF jets", coarseLabel[ci]));
      if(ci == 0){ TLegend *lg = makeLegend(0.42, 0.68, 0.95, 0.88, 0.040); lg->AddEntry(h, "#rho = meas. / MC reco", "pe"); lg->AddEntry(in, Form("fit (%s), reco #geq %.0f GeV", fitForm, recoFloor), "l"); lg->AddEntry(ex, "extrapolation below floor", "l"); lg->Draw(); }
    }
    savePdfTight(cv, figDir + "recoWeight" + figTag + ".pdf"); delete cv; }

  // 2. truth / Bayes nominal: reverse (two below-floor treatments), binned = Bayes N=1, genFit
  { TCanvas *cv = new TCanvas("ctu", "", 1040, 920); cv->Divide(2, 2, 0.001, 0.001);
    for(int ci = 0; ci < 4; ci++){ cv->cd(ci + 1);
      panelFrame(ptReportMin, ptDrawMax, 0.4, 1.8, "#it{p}_{T}^{jet} [GeV]", "method / Bayes nominal");
      unity(ptReportMin, ptDrawMax);
      const char *hx[4] = {hexData, okabeHex[3], okabeHex[5], hexCorrected}; const int m4[4] = {markFilledCircle, markOpenSquare, markOpenDiamond, markFilledSquare};
      const char *lb[4] = {"reverse, extrapolated w(reco)", "reverse, w(reco) frozen below floor", "binned #rho / #varepsilon_{MC} (= Bayes N=1)", "genFit, w(gen)"};
      TLegend *lg = ci == 0 ? makeLegend(0.18, 0.64, 0.90, 0.90, 0.038) : nullptr;
      for(int v = 0; v < 4; v++){ TH1D *h = (TH1D*) rTU[ci][v]->Clone(); h->SetDirectory(nullptr); blankUnreported(h); if(v == 1 || v == 2) for(int b = 1; b < NEdge; b++) h->SetBinError(b, 0.);
        styleH(h, hx[v], m4[v], m4[v] == markOpenDiamond ? 1.8 : 1.3); h->Draw("E1 X0 same"); if(lg) lg->AddEntry(h, lb[v], "p"); }
      if(lg) lg->Draw();
      head(Form("PbPb %s, b jets, Bayes N = %d, data-driven prior", coarseLabel[ci], nIterChain[ci]));
    }
    savePdfTight(cv, figDir + "reverseOverBayes" + figTag + ".pdf"); delete cv; }

  // 3. PbPb/pp b jets per Z: Bayes nominal vs reverse vs genFit
  if(rz[0][0] && rz[0][1]){ TCanvas *cv = new TCanvas("crz", "", 1040, 920); cv->Divide(2, 2, 0.001, 0.001);
    for(int ci = 0; ci < 4; ci++){ cv->cd(ci + 1);
      TH1D *h[4] = {nullptr}; double ymax = 1.3;
      for(int m = 0; m < 4; m++){ if(!rz[ci][m]) continue; h[m] = (TH1D*) rz[ci][m]->Clone(); h[m]->SetDirectory(nullptr); blankUnreported(h[m]);
        for(int k = 1; k < NEdge; k++) if(edges[k-1] < ptDrawMax - 1e-6) ymax = std::max(ymax, 1.25*(h[m]->GetBinContent(k) + h[m]->GetBinError(k))); }
      panelFrame(ptReportMin, ptDrawMax, 0., ymax, "#it{p}_{T}^{jet} [GeV]", "#it{b} jets per #it{N}_{Z}: PbPb / pp");
      unity(ptReportMin, ptDrawMax);
      styleH(h[0], hexData, markFilledCircle, 1.2); h[0]->Draw("E1 X0 same");
      styleH(h[1], okabeHex[3], markOpenSquare, 1.3); h[1]->Draw("E1 X0 same");
      styleH(h[2], hexCorrected, markOpenDiamond, 1.8); h[2]->Draw("E1 X0 same");
      if(h[3]){ styleH(h[3], okabeHex[7], markCross, 1.6); h[3]->Draw("E1 X0 same"); }
      head(Form("%s / pp, PF jets, stat. only", coarseLabel[ci]));
      if(ci == 0){ TLegend *lg = makeLegend(0.50, 0.68, 0.95, 0.88, 0.042); lg->AddEntry(h[0], "Bayes (nominal)", "pe"); lg->AddEntry(h[1], "reverse, w(reco)", "pe"); lg->AddEntry(h[2], "genFit, w(gen)", "pe"); if(h[3]) lg->AddEntry(h[3], "rescan, event weight", "pe"); lg->Draw(); }
    }
    savePdfTight(cv, figDir + "RZ_bayesVsReverse" + figTag + ".pdf"); delete cv; }

  // 4. closure: rows = pseudo-data shapes, columns = classes
  { TCanvas *cv = new TCanvas("ccl", "", 4*420, NClo*380); cv->Divide(4, NClo, 0.001, 0.001);
    const char *hx[3] = {okabeHex[3], hexCorrected, hexData}; const int m3[3] = {markOpenSquare, markOpenDiamond, markFilledCircle};
    for(int k = 0; k < NClo; k++) for(int ci = 0; ci < 4; ci++){ cv->cd(k*4 + ci + 1);
      panelFrame(ptReportMin, fitHi, 0.6, 1.9, "#it{p}_{T}^{jet} [GeV]", "unfolded / truth");
      unity(ptReportMin, fitHi);
      TLegend *lg = (k == 0 && ci == 0) ? makeLegend(0.18, 0.66, 0.90, 0.88, 0.045) : nullptr;
      for(int m = 0; m < 3; m++){
        TH1D *h = (TH1D*) clo[ci][k][m]->Clone(); h->SetDirectory(nullptr);
        for(int b = 1; b < NEdge; b++){ h->SetBinError(b, 0.); if(edges[b-1] < ptReportMin - 1e-6 || edges[b] > fitHi + 1e-6 || h->GetBinContent(b) <= 0.) h->SetBinContent(b, -999.); }
        styleH(h, hx[m], m3[m], m3[m] == markOpenDiamond ? 1.8 : 1.3); h->Draw("P same");
        if(lg) lg->AddEntry(h, m == 0 ? "reverse, w(reco)" : m == 1 ? "genFit, w(gen)" : "Bayes, chain N, MC prior", "p"); }
      if(lg){ lg->AddEntry((TObject*)nullptr, "truth: gen #times (g/100)^{-(k + t ln(g/100))}", ""); lg->Draw(); }
      if(k == NClo - 1) head(Form("%s, data-like truth", coarseLabel[ci]));
      else head(Form("%s, k = %.1f, t = %.1f", coarseLabel[ci], cloK[k], cloT[k]));
    }
    savePdfTight(cv, figDir + "closure" + figTag + ".pdf"); delete cv; }
  printf("\nwrote %s and %s{recoWeight,reverseOverBayes,RZ_bayesVsReverse,closure}%s.pdf\n", outPath.Data(), figDir.Data(), figTag.Data());
}
