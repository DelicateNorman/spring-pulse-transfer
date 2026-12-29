"""Find prospective spectra by rounding an almost uniform reference matrix."""
from pathlib import Path
import json
import numpy as np
from scipy.linalg import eigvalsh_tridiagonal

def trial(n):
    N=2*n-1
    r=5*n
    R=8*n
    j=np.arange(1,N)
    b=np.sqrt((r+j)*(r+N-j))/(r+N/2)
    x=np.r_[0.,eigvalsh_tridiagonal(np.zeros(N),b)[n:]]
    i=np.arange(n)
    a=(2*np.rint((R*x-i)/2)+i).astype(int)
    if np.any(np.diff(a)<=0):
        raise ArithmeticError("rounding gave an invalid order")
    # Estimate the common scale using the spectral weights and a forward
    # recurrence. The separate verifier uses the exact supplied integers.
    y=(a/R)**2
    t=np.abs(y[None,:]-y[:,None])
    np.fill_diagonal(t,1.)
    w=-np.log(t).sum(1)
    w[0]+=np.log(2)
    w=np.r_[w[:0:-1],w]
    z=np.r_[-a[:0:-1],a]/R
    v=np.exp((w-w.max())/2)
    v/=np.linalg.norm(v)
    prev=np.zeros_like(v)
    h=[]
    for unused in range(n-1):
        nxt=z*v-prev
        beta=np.linalg.norm(nxt)
        h.append(beta**2)
        prev=beta*v
        v=nxt/beta
    h=np.array(h+h[::-1])
    m=np.r_[1.,np.cumprod(h[::2]/h[1::2])]
    k=m[:-1]*h[::2]
    values=np.r_[m,k]
    scale=round(2000000/(values.min()+values.max()))
    return {"n":n,"a":a.tolist(),"scale_millionths":scale}

if __name__=='__main__':
    rows=[trial(n) for n in [*range(2,258),513,1024,1025]]
    Path("trial.jsonl").write_text("".join(json.dumps(r)+"\n" for r in rows))
    print(len(rows),"trial rows")
