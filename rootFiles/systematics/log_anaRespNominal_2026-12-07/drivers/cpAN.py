import os, re, glob, shutil, filecmp, sys
R='/home/clayton/Analysis/code/bJetRaaAnalysis'; F=R+'/figures'; A=os.path.expanduser('~/Analysis/AN-23-055'); P=A+'/figures_updated/PF'
BK=P+'/archive_preAnaResp_2026-12-07'
T='noFlatJEU_fakeGeoOnly_csvV2_2D7bins_nIterOpt_noRecoFloor_normSep_noStitch'
O=open(R+'/rootFiles/systematics/log_jesOrd4Nominal_2026-12-07/drivers/cpAN.sh').read()
# explicit renames: AN path -> source
m={}
for k in ['results_RZ_doubleRatio','results_RCP_doubleRatio']:
    m[f'results/{k}_PF_MBcaloMatched_JEUppCorr_{T}.pdf']=f'{F}/fullChain_PF_MBcaloMatched/14_fileTag/{k}_PF_MBcaloMatched_JEUppCorr_{T}_smoothSys.pdf'
m[f'results/results_bFraction_PF_MBcaloMatched_JEUppCorr_{T}.pdf']=f'{F}/fullChain_PF_MBcaloMatched/14_fileTag/results_bFraction_PF_MBcaloMatched_JEUppCorr_{T}_smoothSys.pdf'
m[f'results/bJetRZ_vsATLAS_bJetRAA_PF_MBcaloMatched_JEUppCorr_{T}.pdf']=f'{F}/fullChain_PF_MBcaloMatched/14_fileTag/bJetRZ_vsATLAS_bJetRAA_PF_MBcaloMatched_JEUppCorr_{T}_smoothSys.pdf'
m[f'results/doubleRatio_vsATLAS_PF_MBcaloMatched_JEUppCorr_{T}_row.pdf']=f'{F}/fullChain_PF_MBcaloMatched/14_fileTag/doubleRatio_vsATLAS_PF_MBcaloMatched_JEUppCorr_{T}_smoothSys_row.pdf'
m['results/bJetsPerZ_spectra_grid_7bins.pdf']=f'{F}/systematics/bJetsPerZ_PF_MBcaloMatched_{T}_smoothSys_spectra_grid.pdf'
for q in ['bFraction','bJetsPerZ','doubleRatio','RCP_b','RCP_bOverIncl','RZ_b']:
    m[f'sys/bJets/sysBreakdown_PF_{q}_bayes_{T}.pdf']=f'{F}/systematics/sysBreakdown_PF_{q}_bayes_{T}_smoothSys.pdf'
for q in ['RZ_b','doubleRatio','bJetsPerZ']:
    m[f'sys/tables7bins/{q}.tex']=f'{F}/systematics/tables/sysSummary_PF_{q}_bayes_{T}_smoothSys.tex'
# same-name files: find the unique source with that basename
used=re.findall(r'\{(figures_updated/PF/[^}]*)\}', ''.join(open(f).read() for f in glob.glob(A+'/src/*.tex')))
stamp=os.path.getmtime('/tmp/claude-1000/s/450777214161/scratchpad/stamp')
new={}
for d,_,fs in os.walk(F):
    for f in fs:
        p=os.path.join(d,f)
        if os.path.getmtime(p)>=stamp or f=='bJetFraction_mcClosure_PF_surf_7bins.pdf': new.setdefault(f,[]).append(p)
for u in used:
    rel=u[len('figures_updated/PF/'):]
    if rel in m: continue
    b=os.path.basename(rel)
    if b in new:
        if len(new[b])!=1: print('AMBIGUOUS',rel,new[b]); continue
        m[rel]=new[b][0]
for rel,src in sorted(m.items()):
    dst=P+'/'+rel
    if not os.path.exists(src): print('MISSING source',src); continue
    if os.path.exists(dst):
        os.makedirs(os.path.dirname(BK+'/'+rel),exist_ok=True)
        if not os.path.exists(BK+'/'+rel): shutil.copy2(dst,BK+'/'+rel)
    shutil.copy(src,dst); print('  ',rel, '' if os.path.getmtime(src)>=stamp else '(source not remade now)')
