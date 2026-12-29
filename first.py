from flint import fmpq as Q, fmpq_poly as Poly
from itertools import combinations,count as integers
from fractions import Fraction
import sys

def cost(a,alpha):
    n=len(a)
    p=Poly([1])
    q=Poly([1])
    z=Poly([0,1])
    for i,x in enumerate(a):
        t=Poly([-x*x,0,1]) if i else z
        if (n-1-i)%2==0:
            p*=t
        else:
            q*=t
    b=[]
    for j in range(n-1,0,-1):
        h=z*q-p
        v=h[j-1]
        p,q=q,h/v
        b.append(v/(2 if j==n-1 else 1))
    bs=b[::-1]+b
    m=[Q(1)]
    k=[]
    for j in range(0,2*n-2,2):
        k.append(m[-1]*bs[j])
        m.append(k[-1]/bs[j+1])
    if min(m)<alpha*max(m) or min(k)<alpha*max(k):
        return None
    return alpha*max(k)/min(m)

def solve(n,alpha):
    if n<2 or not (Q(1,3)<=alpha<1):
        raise ValueError("require n>=2, 0<delta<=1/2")
    best=None
    winners=[]
    count=0
    for j in integers(n-1,2):
        if best is not None and alpha*j*j>4*best:
            return best,winners,count,j
        for z in combinations(range(1,(j+n-1)//2),n-2):
            a=(0,)+tuple(2*v-i for i,v in enumerate(z,1))+(j,)
            c=cost(a,alpha)
            count+=1
            if c is None:
                continue
            if best is None or c<best:
                best,winners=c,[a]
            elif c==best:
                winners.append(a)

if __name__=='__main__':
    if len(sys.argv)==1:
        for n in range(2,8):
            print(n,solve(n,Q(9,11)))
    elif len(sys.argv)==3:
        n=int(sys.argv[1])
        delta=Fraction(sys.argv[2])
        if not 0<delta<=Fraction(1,2):
            raise ValueError("tolerance must lie in (0,1/2]")
        a,b=delta.as_integer_ratio()
        print(n,solve(n,Q(b-a,b+a)))
    else:
        raise SystemExit("usage: python first.py [n delta]")
