"""Independent enumeration by weak compositions and the spectral measure of B."""
from flint import fmpq as Q
from math import prod,lcm
from itertools import accumulate

def multiplicities(k,total):
    if k==1:
        yield (total,)
    else:
        for j in range(total+1):
            for tail in multiplicities(k-1,total-j):
                yield (j,)+tail

def check_list(a):
    y=[v*v for v in a]
    n=len(y)
    den=[prod(abs(v-u) for u in y if u!=v) for v in y]
    D=lcm(*den)
    w=[D//t for t in den]
    prev=[Q(0)]*n
    v=[Q(1)]*n
    mass=[Q(1)]
    spring=[]
    norm=H=sum(w)
    beta=Q(0)
    for j in range(n-1):
        d=sum(t*u*s*s for t,u,s in zip(w,y,v))/norm
        nxt=[(u-d)*s-beta*p for u,s,p in zip(y,v,prev)]
        h=sum(t*s*s for t,s in zip(w,nxt))
        mass.append(H*nxt[0]**2/h)
        spring.append(-H*v[0]*nxt[0]/norm)
        if 11*min(mass)<9*max(mass) or 11*min(spring)<9*max(spring):
            return None
        beta=h/norm
        norm=h
        prev,v=v,nxt
    return Q(9,11)*max(spring)/min(mass)

if __name__=='__main__':
    for n in range(2,8):
        ans=[]
        count=0
        extra=0
        while not ans or 9*(n-1+2*extra)**2<=44*min(ans)[0]:
            for seq in multiplicities(n-1,extra):
                a=tuple(accumulate((0,)+tuple(1+2*t for t in seq)))
                c=check_list(a)
                count+=1
                if c is not None:
                    ans.append((c,a))
            extra+=1
        best=min(ans)[0]
        print(n,(best, [a for c,a in ans if c==best],count,n-1+2*extra))
