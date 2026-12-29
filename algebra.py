"""Exact checks of the projection, displacement and derivative formulas."""
from flint import fmpq as Q,fmpq_mat as M
from math import prod

def need(ok):
    if not ok:
        raise ArithmeticError("identity failed")

def mat(a,b,f):
    return M(a,b,[f(i,j) for i in range(a) for j in range(b)])

def diagonal(d):
    return mat(len(d),len(d),lambda i,j:d[i] if i==j else 0)

def power(x,j):
    return x**j if j else Q(1)

def projection(x,w,d,shift=0,stride=1):
    # Conjugate away the square roots of the weights.
    if d==0:
        return M(len(x),len(x))
    V=mat(d,len(x),lambda i,j:power(x[j],stride*i+shift))
    T=V.transpose()
    W=diagonal(w)
    return T*(V*W*T).inv()*V*W

def check(n):
    N=2*n-1
    r=Q(3*n+4,7)
    A=mat(N,N,lambda i,j:1 if j==i+1 else (r+i)*(r+N-i) if j==i-1 else 0)
    X=diagonal([i+1-n for i in range(N)])
    C=A*X-X*A
    need(A*C-C*A==4*X+diagonal([-2*r*(r+N)]+[0]*(N-2)+[2*r*(r+N)]))

    x=[Q(i*i+i+1,2*n+1) if i else Q(0) for i in range(n)]
    dx=[Q((-1)**i*i,i+1) for i in range(n)]
    y=[v*v for v in x]
    dy=[2*v*d for v,d in zip(x,dx)]
    W=[1/prod(abs(v-t) for t in y if t!=v) for v in y]
    z=[-v for v in x[:0:-1]]+x
    w=[v/2 for v in W[:0:-1]]+[W[0]]+[v/2 for v in W[1:]]
    A=mat(n,n,lambda i,j:(dy[i]-dy[j])/(y[i]-y[j]) if i!=j else 0)
    rho=[sum(A[i,j] for j in range(n)) for i in range(n)]
    t=[Q(0)]+[dy[i]/y[i] for i in range(1,n)]
    def diffmoment(j):
        return sum(W[i]*(j*power(y[i],j-1)*dy[i]-rho[i]*power(y[i],j))
                   for i in range(n)) if j else -sum(v*u for v,u in zip(W,rho))
    for h in range(N+1):
        j,k=(h+1)//2,h//2
        E=projection(x,W,j,0,2)
        O=projection(x,W,k,1,2)
        P=projection(z,w,h)
        B=mat(n-1,n-1,lambda i,l:P[n+i,n-2-l])
        need(2*B==mat(n-1,n-1,lambda i,l:E[i+1,l+1]-O[i+1,l+1]))
        Z=diagonal(x[1:])
        need((Z*B+B*Z).rank()<=2)
        if h==0:
            continue
        b=0 if h%2 else 1
        U=E if not b else O
        L=-sum(U[i,i]*(rho[i]-b*t[i]) for i in range(n))
        L+=sum(A[i,l]*(U[i,i]*U[l,l]-U[i,l]*U[l,i]) for i in range(n) for l in range(n))
        D=mat(j,j,lambda i,l:sum(v*power(q,i+l+b) for v,q in zip(W,y)))
        dD=mat(j,j,lambda i,l:diffmoment(i+l+b))
        T=D.inv()*dD
        need(L==sum(T[i,i] for i in range(j)))

if __name__=='__main__':
    for n in range(2,13):
        check(n)
    print("11 double commutators, 154 folded projection comparisons and 143 derivatives verified exactly")
