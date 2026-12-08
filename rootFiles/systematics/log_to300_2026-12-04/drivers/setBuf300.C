// 300-500 GeV purity buffer = the 200-300 GeV fit (purity value, its stat. error and absolute syst.); relative sources kept
void setBuf300(const char *fn){
  TFile f(fn, "UPDATE"); std::vector<TString> names;
  for(auto k : *f.GetListOfKeys()){ TString n = k->GetName();
    if(n.BeginsWith("h_bPurity_nominal") || n.BeginsWith("h_bPurity_sysAbs") || n.BeginsWith("h_sysAbs_total")) names.push_back(n); }
  for(auto &n : names){
    TH1 *h = (TH1*) f.Get(n); const int a = h->FindBin(250.), b = h->FindBin(400.);
    printf("%-26s 300-500: %.4f +- %.4f -> %.4f +- %.4f\n", n.Data(), h->GetBinContent(b), h->GetBinError(b), h->GetBinContent(a), h->GetBinError(a));
    h->SetBinContent(b, h->GetBinContent(a)); h->SetBinError(b, h->GetBinError(a)); h->Write(n, TObject::kOverwrite); }
  TNamed *in = (TNamed*) f.Get("info"); TString t = in ? in->GetTitle() : "";
  t += " | 2026-12-04 (user: 80-300 GeV nominal): 300-500 GeV reco buffer purity set to the 200-300 GeV fit; previous file in backup_2026-12-04_preTo300/";
  TNamed("info", t.Data()).Write("info", TObject::kOverwrite); }
