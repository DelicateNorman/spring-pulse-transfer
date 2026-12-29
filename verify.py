"""Certify the finite pulse transfer examples by tridiagonal polynomial division."""
import json
from pathlib import Path
from flint import arb,arb_poly,ctx

def need(ok,why):
    if not ok:
        raise ValueError(why)

def recover(row,precision=None):
    n=row['n']
    R=8*n
    ctx.prec=precision if precision else 11*n+160
    a=row['a']
    scale=row['scale_millionths']
    need(type(scale) is int and scale>0,"scale")
    need(type(n) is int and n>=2 and len(a)==n,"length")
    need(all(type(v) is int for v in a) and a[0]==0,"origin")
    need(all(a[i-1]<a[i] for i in range(1,n)),"order")
    need(all((v-i)%2==0 for i,v in enumerate(a)),"phase")
    z=arb_poly([0,1])
    p=arb_poly([1])
    q=arb_poly([1])
    for i,x in enumerate(a):
        f=z if i==0 else arb_poly([-(arb(x)/R)**2,0,1])
        if (n-1-i)%2==0:
            p*=f
        else:
            q*=f
    need(p.degree()==n and q.degree()==n-1,"sector dimensions")
    b=[]
    for j in range(n-1,0,-1):
        h=z*q-p
        c=h[j-1]
        need(c>0,"inconclusive division")
        # Monic by definition. The exact leading coefficient cancels from
        # the quotient so set it directly, avoiding dependency inflation.
        h[j-1]=0
        t=h*(arb(1)/c)
        t[j-1]=1
        need(t.degree()==j-1,"incorrect degree")
        p,q=q,t
        b.append(c/(2 if j==n-1 else 1))
    bs=b[::-1]+b
    m=[arb(scale)/1000000]
    k=[]
    for i in range(0,2*n-2,2):
        k.append(m[-1]*bs[i])
        m.append(k[-1]/bs[i+1])
    return m,k

def verify(row,precision=None):
    n=row['n']
    m,k=recover(row,precision)
    den=25
    num=1 if n>=513 else 2
    need(all(den-num<den*u and den*u<den+num for u in m+k),"tolerance")
    return m,k

def controls(row):
    n=row["n"]
    a=row["a"]
    bad=[dict(row,a=[2]+a[1:]),
         dict(row,a=a[:-1]),
         dict(row,a=a[:-1]+[a[-1]+1]),
         dict(row,a=a[:-1]+[a[-3]]),
         dict(row,scale_millionths=1500000)]
    count=0
    for r,prec in [(r,None) for r in bad]+[(row,40)]:
        try:
            verify(r,prec)
        except ValueError:
            count+=1
        else:
            raise ArithmeticError("negative control accepted")
    return count

if __name__=='__main__':
    rows=[json.loads(s) for s in Path("nodes.jsonl").read_text().splitlines()]
    need([r['n'] for r in rows]==[*range(2,258),513,1024,1025],"coverage")
    print(controls(rows[62]),"negative controls rejected")
    for row in rows:
        m,k=verify(row)
        n=row['n']
        if n in [3,16,64,129,257,513,1024,1025]:
            # Display only. Tolerance checks above use full ball enclosures.
            print(n,"displayed ranges",*((f"{min(map(float,v)):.6f}",f"{max(map(float,v)):.6f}") for v in [m,k]))
    print("strict 8 percent tolerance for n=2,...,257")
    print("strict 4 percent tolerance for n=513,1024,1025")
    print("transfer time 8*pi*n")
