"""Independent folded moments and forward three-term recurrence."""
from pathlib import Path
import json
from flint import fmpq as Q,fmpq_mat,arb,ctx
from verify import recover,need

def exact_moments(row,m,k):
    ctx.prec=2*ctx.prec+80
    n=row['n']
    a=row['a']
    y=[Q(x*x,(8*n)**2) for x in a]
    W=[]
    for i,v in enumerate(y):
        t=Q(1)
        for j,u in enumerate(y):
            if j!=i:
                t*=abs(u-v)
        W.append(1/t)
    h=[sum(v*w for v,w in zip(W,[u**p if p else Q(1) for u in y]))
       for p in range(2*n)]
    def det(j,d):
        return fmpq_mat(j,j,[h[s+t+d] for s in range(j) for t in range(j)]).det()
    F=[Q(1)]+[det(j,0) for j in range(1,n+1)]
    G=[Q(1)]+[det(j,1) for j in range(1,n)]
    c=Q(row['scale_millionths'],1000000)*F[1]
    for j in range(n):
        need(m[j].contains(c*G[j]**2/(F[j]*F[j+1])),"exact mass")
        if j<n-1:
            need(k[j].contains(c*G[j]*G[j+1]/F[j+1]**2),"exact spring")

def forward(row,m,k):
    n=row['n']
    ctx.prec=2*n+250
    y=[v*v for v in row['a']]
    x=[arb(v)/(8*n) for v in row['a']]
    W=[]
    for i,t in enumerate(y):
        p=arb(1)
        for j,u in enumerate(y):
            if i!=j:
                p*=abs(t-u)
        W.append(1/p)
    u=[arb(1)]*n
    v=[arb(0)]*n
    h=sum(W)
    bs=[]
    for j in range(1,n):
        q=[f*g-r for f,g,r in zip(x,u,v)]
        z=sum((a*a)*w for a,w in zip(q,W))
        c=z/h
        need(c>0,"forward norm")
        bs.append(c)
        v=[c*a for a in u]
        u=q
        h=z
    bs+=bs[::-1]
    mm=[arb(row['scale_millionths'])/1000000]
    kk=[]
    for i in range(n-1):
        kk.append(mm[-1]*bs[2*i])
        mm.append(kk[-1]/bs[2*i+1])
    need(all(f.overlaps(g) and min(f.rel_accuracy_bits(),g.rel_accuracy_bits())>=100
         for f,g in zip(mm+kk,m+k)),"comparison")
    return min(v.rel_accuracy_bits() for v in mm+kk)

if __name__=='__main__':
    rows=[json.loads(s) for s in Path("nodes.jsonl").read_text().splitlines()]
    hits=0
    for row in rows:
        n=row["n"]
        if n<=16:
            m,k=recover(row)
            exact_moments(row,m,k)
            hits+=1
        if n in [16,31,64,129,257,513,1024,1025]:
            m,k=recover(row)
            bits=forward(row,m,k)
            print("forward comparison",n,"all parameters overlap with at least 100 accurate bits")
    print(hits,"exact moment comparisons")
