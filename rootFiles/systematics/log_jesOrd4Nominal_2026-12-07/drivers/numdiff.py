import sys,difflib
a=[l for l in open(sys.argv[1]).read().split('\n') if not l.startswith('Processing')]
b=[l for l in open(sys.argv[2]).read().split('\n') if not l.startswith('Processing')]
n=0
for x,y in zip(a,b):
    if x!=y:
        tx=x.split(); ty=y.split()
        if len(tx)==len(ty):
            head=' '.join(tx[:3])
            d=[f"#{i}:{p}>{q}" for i,(p,q) in enumerate(zip(tx,ty)) if p!=q]
            print(head,'||',' '.join(d))
        else: print('- '+x+'\n+ '+y)
        n+=1
print('lines',len(a),len(b),'changed',n)
