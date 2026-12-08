# replace note table rows: whitespace-normalized match of old dump lines, then the purity table
import glob, re
R='/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/systematics/'
F=R+'log_lightDJNominal_2026-12-07/'; L=R+'log_outlierNominal_2026-12-07/'
norm=lambda s:' '.join(s.split())
files={p:open(p).read().split('\n') for p in glob.glob('/home/clayton/Analysis/AN-23-055/src/*.tex')}
done=set()
for m in ['dumpAN2','dumpBtab','dumpSys']:
    a=open(F+'40_%s.txt'%m).read().split('\n'); b=open(L+'40_%s.txt'%m).read().split('\n')
    n=miss=0
    for x,y in zip(a,b):
        if x==y or not x.rstrip().endswith('\\\\'): continue
        hit=0
        for p,ls in files.items():
            for i,l in enumerate(ls):
                if (p,i) not in done and norm(l)==norm(x):
                    ls[i]=l[:len(l)-len(l.lstrip())]+y.strip(); done.add((p,i)); hit+=1
        n+=hit
        if not hit: miss+=1; print('  no match:',norm(x)[:90])
    print(m,'replaced',n,'unmatched',miss)
new={l.split('&')[0].strip():l.strip() for l in open(L+'40_purRows.txt') if '&' in l}
p='/home/clayton/Analysis/AN-23-055/src/BJetIdentification.tex'; ls=files[p]
i=next(k for k,l in enumerate(ls) if 'label{tab:bPurity}' in l); n=0
for k in range(i-16,i):
    key=ls[k].split('&')[0].strip()
    if key in new and ls[k].count('&')==5:
        old=ls[k].split('&'); nw=new[key].rstrip('\\').split('&')   # merged table: keep the pp column
        ls[k]='&'.join(old[:2])+'& '+' & '.join(x.strip() for x in nw[1:])+' \\\\'; n+=1
print('purity rows',n)
for p,ls in files.items():
    s='\n'.join(ls)
    if s!=open(p).read(): open(p,'w').write(s); print('wrote',p.split('/')[-1])
