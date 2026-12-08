// Purity files with the JES (JEU) and JER sources REPLACED by those of another purity file, totals rebuilt
// (2026-11-17, user: "since we don't have the rescans yet, lets look at what happens if we use a placeholder for JER/JES
// from the 1d fits"). The 2D-fit JES / JER come from the 1D template ratio T_var / T0 applied to the 2D templates
// (systematics_CSVv2_2D_PF.C), which is set by template statistics in central PbPb (studyPurityJER_PF.C); the refit with
// varied-jet templates (refitPurityJESJER_PF.C) waits for the PYTHIA+HYDJET rescans. Until then this swaps in the JES / JER
// of a 1D ptRel fit, default the ptRel-only fit of all muon-tagged jets (bPuritySys_total_PFJets_pp.root,
// bPuritySys_PFJets_PbPb.root, 4-bin axis); each target bin takes the source value at its centre, so a 7-bin window gets
// the value of the 4-bin window that contains it. Everything else is copied; h_sysRel_total = quadrature of the seven
// sources, h_sysRel_uncorr = quadrature of fitRangeHigh, tplStat, JEU, JER, fakeMuJet (as written by the 2D macros),
// h_sysAbs_total and the error of h_bPurity_sysAbs = total x purity. Central values untouched.
// Usage, from src/systematics/:
//   root -l -b -q 'makePurityJESPlaceholder_PF.C("_csvV2_2D7bins", "_csvV2_2D7binsPtRelJES")'
// then the chain with BJET_PURITY_VARIANT=csvV2__2D7binsPtRelJES (and the _nIterOpt symlinks for BJET_NITER=opt).
const char *srcKeyPH[7] = {"bGS", "cMult", "fitRangeHigh", "tplStat", "JEU", "JER", "fakeMuJet"};

bool replaceJESJER(TFile *fin, TFile *fsrc, TFile *fout, TString sx){
  // copy every key of this system, then overwrite
  fout->cd();
  TIter it(fin->GetListOfKeys()); TKey *k;
  std::map<TString, TH1*> h;
  while((k = (TKey*) it())){
    TString n = k->GetName();
    if(sx == "" ? n.Contains("_C") : !n.EndsWith(sx)) continue;
    TObject *o = k->ReadObj();
    if(o->InheritsFrom("TH1")){ TH1 *c = (TH1*) o->Clone(n); c->SetDirectory(fout); h[n] = c; }
  }
  for(const char *src : {"JEU", "JER"}){
    TString n = Form("h_sysRel_%s%s", src, sx.Data());
    TH1 *s = (TH1*) fsrc->Get(n), *t = h[n];
    if(!s || !t){ printf("ERROR: %s missing\n", n.Data()); return false; }
    for(int i = 1; i <= t->GetNbinsX(); i++){ const double x = t->GetBinCenter(i); t->SetBinContent(i, s->GetBinContent(s->FindBin(x))); t->SetBinError(i, 0.); }
  }
  TH1 *T = h["h_sysRel_total" + sx], *U = h["h_sysRel_uncorr" + sx], *P = h["h_bPurity_nominal" + sx], *A = h["h_sysAbs_total" + sx], *B = h["h_bPurity_sysAbs" + sx];
  if(!T || !U || !P || !A || !B){ printf("ERROR: total histograms missing for '%s'\n", sx.Data()); return false; }
  for(int i = 1; i <= T->GetNbinsX(); i++){
    double s2 = 0., u2 = 0.;
    for(int q = 0; q < 7; q++){ TH1 *v = h[Form("h_sysRel_%s%s", srcKeyPH[q], sx.Data())]; const double x = v ? v->GetBinContent(i) : 0.; s2 += x*x; if(q >= 2) u2 += x*x; }
    T->SetBinContent(i, sqrt(s2)); U->SetBinContent(i, sqrt(u2));
    A->SetBinContent(i, sqrt(s2)*P->GetBinContent(i)); B->SetBinError(i, sqrt(s2)*P->GetBinContent(i));
  }
  for(auto &kv : h) kv.second->Write();
  return true;
}

void makePurityJESPlaceholder_PF(TString inTag = "_csvV2_2D7bins", TString outTag = "_csvV2_2D7binsPtRelJES",
                                 TString srcPP = "bPuritySys_total_PFJets_pp.root", TString srcAA = "bPuritySys_PFJets_PbPb.root"){
  const TString d = "../../rootFiles/systematics/";
  TFile *ip = TFile::Open(d + "bPuritySys_total_PFJets_pp" + inTag + ".root"), *ia = TFile::Open(d + "bPuritySys_PFJets_PbPb" + inTag + ".root");
  TFile *sp = TFile::Open(d + srcPP), *sa = TFile::Open(d + srcAA);
  if(!ip || !ia || !sp || !sa){ printf("ERROR: inputs\n"); return; }
  TFile *op = TFile::Open(d + "bPuritySys_total_PFJets_pp" + outTag + ".root", "RECREATE");
  if(!replaceJESJER(ip, sp, op, "")) return;
  TNamed info("info", Form("%s with JEU / JER replaced by those of %s (makePurityJESPlaceholder_PF.C, 2026-11-17); totals rebuilt. VARIANT, placeholder.", ip->GetName(), srcPP.Data())); info.Write();
  op->Close();
  TFile *oa = TFile::Open(d + "bPuritySys_PFJets_PbPb" + outTag + ".root", "RECREATE");
  for(const char *c : {"_C4", "_C3", "_C2", "_C1"}) if(!replaceJESJER(ia, sa, oa, c)) return;
  TNamed infoA("info", Form("%s with JEU / JER replaced by those of %s (makePurityJESPlaceholder_PF.C, 2026-11-17); totals rebuilt. VARIANT, placeholder.", ia->GetName(), srcAA.Data())); infoA.Write();
  oa->Close();
  printf("wrote %sbPuritySys_{total_PFJets_pp,PFJets_PbPb}%s.root\n", d.Data(), outTag.Data());
}
