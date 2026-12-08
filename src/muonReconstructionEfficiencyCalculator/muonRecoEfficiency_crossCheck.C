// Independent cross-check of the muon reconstruction + tight-ID efficiency.
//
// Written separately from muonReconstructionEfficiencyCalculator.C and the
// *_scan_muonReco.C scans that feed it, and deliberately different in every
// place where the two could hide the same mistake:
//
//   input      reads the HiForest directly with plain TTree branches -- no
//              eventMap, no skim
//   gen muons  the ggHiNtuplizer MC block (mcPID, mcStatus == 1), not the
//              HiGenParticleAna collection the scan uses
//   matching   one-to-one: every (gen, reco) pair within dRmax is sorted by
//              dR and assigned greedily, so each reco muon is used once and
//              each gen muon takes its closest free partner. The scan takes the
//              first reco muon it meets inside epsilon, which need not be the
//              closest.
//   tight ID   implemented here from the CMS definition with a FLOAT chi2/ndf;
//              isQualityMuon_tight() takes chi2 as an int, so 10 <= chi2 < 11
//              passes there. Both are evaluated and the difference reported.
//   pT axis    efficiency is formed with numerator and denominator both on GEN
//              pT ("same-variable"). The production calculator divides a
//              numerator on RECO pT by a denominator on GEN pT; that version is
//              filled too so the two definitions can be compared directly.
//
// Efficiency = sum of event weights (pThat weight from the forest) of gen
// muons with a matched tight reco muon, over all gen muons, |eta_gen| < 2.0.
// Uncertainties are Clopper-Pearson on the effective number of entries
// (sumw^2/sumw2), which reduces to the exact binomial interval for unit weights.
//
// Usage (run from this directory):
//   root -l -b -q 'muonRecoEfficiency_crossCheck.C("forest.root", false, "out_pp.root")'
//   root -l -b -q 'muonRecoEfficiency_crossCheck.C("files.txt",   true,  "out_PbPb.root")'
// A path ending in .txt is read as a list of forest files, one per line.

#include "TFile.h"
#include "TTree.h"
#include "TChain.h"
#include "TH1D.h"
#include "TEfficiency.h"
#include "TMath.h"
#include "TVector2.h"
#include "TString.h"
#include "TSystem.h"
#include <vector>
#include <algorithm>
#include <fstream>
#include <cstdio>

namespace mrc {

const double etaMax   = 2.0;
const double ptCut    = 15.0;
const double vzMax    = 15.0;
const int    hiBinShift = 10;          // MC centrality convention of the analysis
const int    nClass   = 5;             // 0 = inclusive (pp: the only one)
const int    hiBinEdge[5] = {0, 20, 60, 100, 160};
const char  *className[nClass] = {"all", "0-10%", "10-30%", "30-50%", "50-80%"};

const std::vector<double> ptEdges  = {15, 20, 25, 30, 40, 50, 70, 100};
const std::vector<double> etaEdges = {-2.0, -1.2, -0.4, 0.4, 1.2, 2.0};

double dR(double e1, double p1, double e2, double p2)
{
  double dp = TVector2::Phi_mpi_pi(p1 - p2);
  return std::sqrt((e1 - e2) * (e1 - e2) + dp * dp);
}

// CMS tight muon, float chi2
bool tightFloat(float chi2, float d0, float dz, int muHits, int pixHits,
                int isGlobal, int isPF, int stations, int trkLayers)
{
  return chi2 >= 0 && chi2 < 10. && std::fabs(d0) < 0.2 && std::fabs(dz) < 0.5 &&
         muHits > 0 && pixHits > 0 && isGlobal && isPF && stations > 1 && trkLayers > 5;
}

// the production definition, reproduced exactly (int chi2, -99 sentinel)
bool tightInt(float chi2f, float d0, float dz, int muHits, int pixHits,
              int isGlobal, int isPF, int stations, int trkLayers)
{
  int chi2 = (int) chi2f;
  return !(chi2 == -99 || chi2 > 10 || std::fabs(d0) > 0.2 || std::fabs(dz) > 0.5 ||
           muHits <= 0 || pixHits <= 0 || isGlobal == 0 || isPF == 0 ||
           stations <= 1 || trkLayers <= 5);
}

struct Hists {
  TH1D *den_pt, *num_pt, *num_pt_intChi2, *num_recoPt, *den_eta, *num_eta;
  TH1D *den_int, *num_int, *num_int_recoPt;   // single bin: pT > 15
  TH1D *den_pt_uw, *num_pt_uw, *den_int_uw, *num_int_uw, *num_int_recoPt_uw;  // unit weights
  void book(const char *tag)
  {
    auto mk = [&](const char *n, const std::vector<double> &e) {
      TH1D *h = new TH1D(Form("%s_%s", n, tag), "", e.size() - 1, e.data());
      h->Sumw2(); h->SetDirectory(nullptr); return h; };
    den_pt = mk("den_genPt", ptEdges);       num_pt = mk("num_genPt", ptEdges);
    num_pt_intChi2 = mk("num_genPt_intChi2", ptEdges);
    num_recoPt = mk("num_recoPt", ptEdges);
    den_eta = mk("den_genEta", etaEdges);    num_eta = mk("num_genEta", etaEdges);
    std::vector<double> one = {ptCut, 1e4};
    den_int = mk("den_int", one); num_int = mk("num_int", one); num_int_recoPt = mk("num_int_recoPt", one);
    den_pt_uw = mk("den_genPt_uw", ptEdges); num_pt_uw = mk("num_genPt_uw", ptEdges);
    den_int_uw = mk("den_int_uw", one); num_int_uw = mk("num_int_uw", one); num_int_recoPt_uw = mk("num_int_recoPt_uw", one);
  }
  void write() { for (TH1D *h : {den_pt, num_pt, num_pt_intChi2, num_recoPt, den_eta, num_eta,
                                 den_int, num_int, num_int_recoPt, den_pt_uw, num_pt_uw,
                                 den_int_uw, num_int_uw, num_int_recoPt_uw}) h->Write(); }
};

// efficiency and 68% CP interval on effective counts
void eff(TH1D *num, TH1D *den, int b, double &e, double &lo, double &hi)
{
  double sw = den->GetBinContent(b), sw2 = std::pow(den->GetBinError(b), 2);
  double k  = num->GetBinContent(b);
  e = sw > 0 ? k / sw : 0;
  double s = sw2 > 0 ? sw / sw2 : 1.;               // unit-weight equivalent
  double N = sw * s, K = std::min(k * s, N);
  lo = e - TEfficiency::ClopperPearson(N, K, 0.682689, false);
  hi = TEfficiency::ClopperPearson(N, K, 0.682689, true) - e;
}

} // namespace mrc

void muonRecoEfficiency_crossCheck(TString input, bool isPbPb, TString output,
                                   double dRmax = 0.1)
{
  using namespace mrc;

  TChain evt("hiEvtAnalyzer/HiTree"), mu("ggHiNtuplizerGED/EventTree"), skim("skimanalysis/HltTree");
  if (input.EndsWith(".txt")) {
    std::ifstream in(input.Data()); std::string f;
    while (in >> f) { evt.Add(f.c_str()); mu.Add(f.c_str()); skim.Add(f.c_str()); }
  } else { evt.Add(input); mu.Add(input); skim.Add(input); }
  evt.AddFriend(&mu); evt.AddFriend(&skim);

  Float_t vz, weight; Int_t hiBin = -1;
  std::vector<float> *muPt = 0, *muEta = 0, *muPhi = 0, *muChi2 = 0, *muD0 = 0, *muDz = 0;
  std::vector<int>   *muHits = 0, *pixHits = 0, *isGlobal = 0, *isPF = 0, *stations = 0, *trkLayers = 0;
  std::vector<int>   *mcPID = 0, *mcStatus = 0;
  std::vector<float> *mcPt = 0, *mcEta = 0, *mcPhi = 0;

  evt.SetBranchStatus("*", 0);
  for (const char *b : {"vz", "weight", "hiBin", "muPt", "muEta", "muPhi", "muChi2NDF", "muInnerD0",
                        "muInnerDz", "muMuonHits", "muPixelHits", "muIsGlobal", "muIsPF", "muStations",
                        "muTrkLayers", "mcPID", "mcStatus", "mcPt", "mcEta", "mcPhi"})
    evt.SetBranchStatus(b, 1);
  evt.SetBranchAddress("vz", &vz);         evt.SetBranchAddress("weight", &weight);
  evt.SetBranchAddress("hiBin", &hiBin);
  evt.SetBranchAddress("muPt", &muPt);     evt.SetBranchAddress("muEta", &muEta);
  evt.SetBranchAddress("muPhi", &muPhi);   evt.SetBranchAddress("muChi2NDF", &muChi2);
  evt.SetBranchAddress("muInnerD0", &muD0); evt.SetBranchAddress("muInnerDz", &muDz);
  evt.SetBranchAddress("muMuonHits", &muHits); evt.SetBranchAddress("muPixelHits", &pixHits);
  evt.SetBranchAddress("muIsGlobal", &isGlobal); evt.SetBranchAddress("muIsPF", &isPF);
  evt.SetBranchAddress("muStations", &stations); evt.SetBranchAddress("muTrkLayers", &trkLayers);
  evt.SetBranchAddress("mcPID", &mcPID);   evt.SetBranchAddress("mcStatus", &mcStatus);
  evt.SetBranchAddress("mcPt", &mcPt);     evt.SetBranchAddress("mcEta", &mcEta);
  evt.SetBranchAddress("mcPhi", &mcPhi);

  // event filters, as in the analysis configs
  std::vector<std::string> filters = isPbPb
    ? std::vector<std::string>{"pprimaryVertexFilter", "pclusterCompatibilityFilter", "phfCoincFilter2Th4"}
    : std::vector<std::string>{"pPAprimaryVertexFilter", "pBeamScrapingFilter"};
  std::vector<Int_t> fval(filters.size(), 1);
  for (size_t i = 0; i < filters.size(); i++) {
    if (!skim.GetBranch(filters[i].c_str())) { printf("filter %s absent, not applied\n", filters[i].c_str()); continue; }
    evt.SetBranchStatus(filters[i].c_str(), 1);
    evt.SetBranchAddress(filters[i].c_str(), &fval[i]);
  }

  Hists H[nClass];
  for (int c = 0; c < nClass; c++) H[c].book(Form("C%d", c));

  long nEvt = evt.GetEntries(), nUsed = 0, nIntOnlyPass = 0, nMatchedTight = 0;
  for (long i = 0; i < nEvt; i++) {
    evt.GetEntry(i);
    if (std::fabs(vz) > vzMax) continue;
    bool bad = false; for (int v : fval) if (!v) bad = true;
    if (bad) continue;
    double w = weight > 0 ? weight : 1.;

    int cls = 0;
    if (isPbPb) {
      int hb = hiBin - hiBinShift;
      cls = -1;
      for (int c = 1; c < nClass; c++) if (hb >= hiBinEdge[c - 1] && hb < hiBinEdge[c]) cls = c;
      if (cls < 0) continue;
    }
    nUsed++;

    // gen muons in acceptance
    std::vector<int> gen;
    for (size_t g = 0; g < mcPID->size(); g++)
      if (std::abs(mcPID->at(g)) == 13 && mcStatus->at(g) == 1 && std::fabs(mcEta->at(g)) < etaMax)
        gen.push_back(g);
    if (gen.empty()) continue;

    // one-to-one matching, closest pairs first
    struct Pair { double d; int g, r; };
    std::vector<Pair> pairs;
    for (int g : gen)
      for (size_t r = 0; r < muPt->size(); r++) {
        double d = dR(mcEta->at(g), mcPhi->at(g), muEta->at(r), muPhi->at(r));
        if (d < dRmax) pairs.push_back({d, g, (int) r});
      }
    std::sort(pairs.begin(), pairs.end(), [](const Pair &a, const Pair &b) { return a.d < b.d; });
    std::vector<int> matchOf(mcPID->size(), -1), used(muPt->size(), 0);
    for (auto &p : pairs)
      if (matchOf[p.g] < 0 && !used[p.r]) { matchOf[p.g] = p.r; used[p.r] = 1; }

    for (int g : gen) {
      double pt = mcPt->at(g), eta = mcEta->at(g);
      int r = matchOf[g];
      bool tF = false, tI = false;
      if (r >= 0) {
        tF = tightFloat(muChi2->at(r), muD0->at(r), muDz->at(r), muHits->at(r), pixHits->at(r),
                        isGlobal->at(r), isPF->at(r), stations->at(r), trkLayers->at(r));
        tI = tightInt(muChi2->at(r), muD0->at(r), muDz->at(r), muHits->at(r), pixHits->at(r),
                      isGlobal->at(r), isPF->at(r), stations->at(r), trkLayers->at(r));
        if (tI && !tF && pt > ptCut) nIntOnlyPass++;
        if (tF && pt > ptCut) nMatchedTight++;
      }
      for (int c : {0, cls}) {
        if (isPbPb == false && c != 0) continue;
        H[c].den_pt->Fill(pt, w);
        H[c].den_int->Fill(pt, w);
        H[c].den_pt_uw->Fill(pt); H[c].den_int_uw->Fill(pt);
        if (pt > ptCut) H[c].den_eta->Fill(eta, w);
        if (tF) {
          H[c].num_pt->Fill(pt, w);
          H[c].num_int->Fill(pt, w);
          if (pt > ptCut) H[c].num_eta->Fill(eta, w);
          // production definition: numerator on the RECO pT of the matched muon
          H[c].num_recoPt->Fill(muPt->at(r), w);
          H[c].num_int_recoPt->Fill(muPt->at(r), w);
          H[c].num_pt_uw->Fill(pt); H[c].num_int_uw->Fill(pt); H[c].num_int_recoPt_uw->Fill(muPt->at(r));
        }
        if (tI) H[c].num_pt_intChi2->Fill(pt, w);
        if (c == cls) break;          // pp: cls == 0, fill once
      }
    }
  }

  printf("\n=== muon reco+tight-ID efficiency cross-check (%s), dR < %.2f ===\n", isPbPb ? "PbPb" : "pp", dRmax);
  printf("  events read %ld, used %ld\n", nEvt, nUsed);
  printf("  matched gen muons (pT > 15) passing tight with int chi2 but failing with float chi2: %ld of %ld\n",
         nIntOnlyPass, nMatchedTight + nIntOnlyPass);
  printf("  pT > 15 GeV, |eta| < 2.0.  gen = numerator and denominator on gen pT;\n"
         "  reco/gen = production definition (numerator on matched reco pT)\n");
  printf("  %-8s %6s | %-24s %-24s | %-24s %-24s\n", "class", "N_gen",
         "weighted, gen", "weighted, reco/gen", "unweighted, gen", "unweighted, reco/gen");
  for (int c = 0; c < (isPbPb ? nClass : 1); c++) {
    double e[4], lo[4], hi[4];
    eff(H[c].num_int, H[c].den_int, 1, e[0], lo[0], hi[0]);
    eff(H[c].num_int_recoPt, H[c].den_int, 1, e[1], lo[1], hi[1]);
    eff(H[c].num_int_uw, H[c].den_int_uw, 1, e[2], lo[2], hi[2]);
    eff(H[c].num_int_recoPt_uw, H[c].den_int_uw, 1, e[3], lo[3], hi[3]);
    printf("  %-8s %6.0f |", isPbPb ? className[c] : "pp", H[c].den_int_uw->GetBinContent(1));
    for (int k = 0; k < 4; k++) printf(" %.3f +%.3f -%.3f   %s", e[k], hi[k], lo[k], k == 1 ? "|" : "");
    printf("\n");
  }
  printf("  pT-differential, unweighted, gen pT, inclusive class:\n");
  for (int b = 1; b <= H[0].den_pt_uw->GetNbinsX(); b++) {
    double e, lo, hi; eff(H[0].num_pt_uw, H[0].den_pt_uw, b, e, lo, hi);
    printf("    %5.0f-%-5.0f  N=%4.0f  eps = %.3f +%.3f -%.3f\n", H[0].den_pt_uw->GetBinLowEdge(b),
           H[0].den_pt_uw->GetBinLowEdge(b + 1), H[0].den_pt_uw->GetBinContent(b), e, hi, lo);
  }

  TFile out(output, "RECREATE");
  for (int c = 0; c < (isPbPb ? nClass : 1); c++) H[c].write();
  out.Close();
  printf("  wrote %s\n", output.Data());
}
