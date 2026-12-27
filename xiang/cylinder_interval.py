#!/usr/bin/env python3
"""Independent fermionic cylinder checks using only checks/data.json.
Python 3.9+, standard library, assertions enabled. Run from repository root.
The certificate is finite. Use the analytic tail and interpolation arguments
of fermion_cylinder.tex to pass to the full parameter interval and lattice.
"""
from fractions import Fraction
from math import comb, factorial, isqrt
from pathlib import Path
from functools import lru_cache
import json
import sys

if not __debug__:
    raise SystemExit("Enable assertions")
src = Path(sys.argv[1]) if len(sys.argv)>1 else Path("submission/inputs/fermionic_v1/cylinder/checks/data.json")
data=json.loads(src.read_text())
assert data['m']==100000 and data['pad']==2 and len(data['nodes'])==3
Q=2**384

class I:
    """Outward dyadic intervals. Both integer endpoints carry denominator Q."""
    __slots__=('lo','hi')
    def __init__(self,a,b):
        assert a<=b
        self.lo=a
        self.hi=b
    def __neg__(self):
        return I(-self.hi,-self.lo)
    def __add__(self,y):
        if isinstance(y,int): return I(self.lo+Q*y,self.hi+Q*y)
        return I(self.lo+y.lo,self.hi+y.hi)
    __radd__=__add__
    def __sub__(self,y): return self+(-y)
    def __rsub__(self,y): return -self+y
    def __mul__(self,y):
        if isinstance(y,int):
            a,b=self.lo*y,self.hi*y
            return I(min(a,b),max(a,b))
        z=(self.lo*y.lo,self.lo*y.hi,self.hi*y.lo,self.hi*y.hi)
        return I(min(z)//Q,-(-max(z)//Q))
    __rmul__=__mul__
    def __truediv__(self,y):
        if isinstance(y,int):
            assert y>0
            return I(self.lo//y,-(-self.hi//y))
        if y.hi<0: return (-self)/(-y)
        assert y.lo>0
        return self*I(Q*Q//y.hi,-(-Q*Q//y.lo))
    def __pow__(self,n):
        assert n>=0
        if n==0:return one
        if n%2:return self*self**(n-1)
        u=self**(n//2)
        return u*u
    def sqrt(self):
        assert self.lo>=0
        return I(isqrt(self.lo*Q),isqrt(self.hi*Q)+1)
    def exp(self):
        # exp(u), |u|<=1/8. The omitted terms of orders >=65 cost <=1/Q.
        x=self/4096
        assert max(abs(x.lo),abs(x.hi))*8<=Q and 2*Q<8**65*factorial(65)
        s=v=one
        for n in range(1,65):
            v=v*x/n
            s=s+v
        return I(s.lo-1,s.hi+1)**4096

def rat(a,b=1):return I(a*Q,a*Q)/b
one=rat(1)
zero=rat(0)
@lru_cache(None)
def root(j):return rat(j).sqrt()
def atan1(d):
    z=sum(Fraction((-1)**i,(2*i+1)*d**(2*i+1)) for i in range(200))
    u=rat(z.numerator,z.denominator)
    assert d**401>Q
    return I(u.lo,u.hi+1)
pi=4*(atan1(2)+atan1(3))  # tangent addition
C=(rat(2)/pi).sqrt()
A=(2,4,5,6,7,8,9)

def get_fields():
    for t,rows in zip((0,2),data['q']):
        idx=[(j,a) for j in range(9-t//2) for a in A if a<=j+t]
        for row in rows:
            assert len(row)==1+len(idx)
            yield t,rat(row[0],10**6),{ja:rat(v,10**6) for ja,v in zip(idx,row[1:])}
fields=list(get_fields())
assert [t for t,b,v in fields]==[0,2,2]

@lru_cache(None)
def rotate(M,p,j,a):
    # Substitute the normalized two-variable monomial directly.
    n=p+j
    if not (0<=a<=n): return zero
    c=sum((-1)**k*comb(p,k)*comb(j,a-k)*root(M)**(p+a-2*k)
          for k in range(max(0,a-j),min(p,a)+1))
    return c*rat(factorial(a)*factorial(n-a),factorial(p)*factorial(j)*(1+M)**n).sqrt()

def H(z):
    # Fourier matrices, with (-i)^(j+k) removed. Use the lowering recurrence.
    M=[[(-z*z/2).exp()]]
    for j in range(1,9):M[0].append(z*M[0][-1]/root(j))
    for j in range(1,9):
        M.append([(z*M[j-1][k]-(root(k)*M[j-1][k-1] if k else 0))/root(j) for k in range(9)])
    return M

def coefficients(k):
    # After removing the phases of H, the product phase is i^(2t-a-b).
    diag={a:-rat(2,3)*sum(v*(v+2*b*rotate(2,t,j,a))
                for t,b,V in fields for (j,u),v in V.items() if a==u) for a in A}
    B=[{(a,b):diag[a] if a==b else zero for a in A for b in A} for T in (0,1)]
    for ell in (1,2):
        z=root(2)*pi*ell/k
        F,G=H(z),H(z/root(3))
        for t,_,V in fields:
            terms={a:[(j,v) for (j,u),v in V.items() if u==a] for a in A}
            for a in A:
                for b in A:
                    if b>a:continue
                    val=rat(2,3)*sum(v*w*F[j][l]*G[t+j-a][t+l-b]
                                  for j,v in terms[a] for l,w in terms[b])
                    for T in (0,1):
                        cos2=2 if T==0 else -1
                        sin2=root(3)*T*(3-2*ell)
                        phase=[cos2,sin2,-cos2,-sin2][(2*t-a-b)%4]
                        B[T][a,b]=B[T][b,a]=B[T][a,b]-val*phase
    return B

def bins(k):
    w=4*k-rat(14,5)
    weights=((1-w)**2,2*w*(1-w),w*w)
    def mix(f):return sum(p*f(r) for p,r in zip(weights,data['nodes']))
    G={(u,v):mix(lambda r:rat(sum(q[u+7]*q[v+7] for q in r['stars']),10**10))
         for u in range(-7,8) for v in range(-7,8)}
    d=[mix(lambda r:rat(2+(r['d']+[0]*32)[i],100000)) for i in range(32)]
    tau=mix(lambda r:rat(r['tau'],100000))
    return G,d,tau

def samples(x,k):
    z=k*x/root(6)
    E=[(k*(root(3)/root(2))/pi.sqrt()).sqrt()*(-z*z/2).exp()]
    E.append(root(2)*z*E[0])
    for j in range(1,9): E.append((root(2)*z*E[j]-root(j)*E[j-1])/root(j+1))
    return E

def det(a,b,c):
    def wedge(y,z):return y[1]*z[3]-y[3]*z[1]
    return a[0]*wedge(b,c)+b[0]*wedge(c,a)+c[0]*wedge(a,b)

def head(k,T,G,d,tau,B):
    X=[x for x in range(-31,32) if (x+T)%3==0]
    P=[-4,-1,2] if T else [-3,0,6]
    free=[x for x in X if x not in P]
    E={x:samples(x,k) for x in X}
    # Eliminate the actual Hermite moment rows by Cramer's rule.
    p,q,r=map(E.get,P)
    D=det(p,q,r)
    cols={}
    for x in free:
        m=E[x]
        f=((k*k-rat(4,5))*min(x*x,100)/24).exp()
        cols[x]=[(x,f)]+[(y,-f*v/D) for y,v in zip(P,(det(m,q,r),det(p,m,r),det(p,q,m)))]
    raw={}
    L={(x,b):sum(E[x][a]*B[a,b] for a in A) for x in X for b in A}
    for x in X:
        for y in X:
            if y>x:continue
            u,v=(x+2*y)//3,(y+2*x)//3
            assert 3*u==x+2*y and 3*v==2*x+y
            exch=-2*C*(k**3)*u*v*(-(u*u+v*v)*k*k/4).exp()
            trimer=tau*sum(L[x,b]*E[y][b] for b in A)
            raw[x,y]=raw[y,x]=exch+trimer+G.get((u,v),0)+(d[abs(x)] if x==y else 0)
    return [sum(a*b*raw[i,j] for i,a in cols[x] for j,b in cols[y]) for x in free for y in free if y<=x]

def node(k):
    G,d,tau=bins(k)
    B=coefficients(k)
    prices=[]
    for p in (0,1):
        L=C*k**3*sum(u*u*(-k*k*u*u/2).exp() for u in range(-12,13) if u%2==p)
        cost=tau*sum(b*b for _,b,_ in fields)+sum(G[u,u] for u in range(-7,8) if u%2==p)
        cost+=sum(d[abs(x)] for x in range(-31,32) if x%2==p)
        prices.append(rat(99,100)*L-cost)
    return prices+head(k,0,G,d,tau,B[0])+head(k,1,G,d,tau,B[1])

def transform(n):
    # Exact forward-difference interpolation in falling factorials, followed by
    # t^k = sum_{i>=k} choose(i,k)/choose(n,k) B^n_i(t).
    D=factorial(n)
    W=[[0]*(n+1) for _ in range(n+1)]
    poly=[1]
    for j in range(n+1):
        for i in range(n+1):
            factor=(D//factorial(j))*sum(c*comb(i,k)*(D//comb(n,k)) for k,c in enumerate(poly) if k<=i)
            for s in range(j+1):
                W[i][s]+=factor*(-1)**(j-s)*comb(j,s)
        poly=[n*a-j*b for a,b in zip([0]+poly,poly+[0])]
    V=[[comb(n,i)*s**i*(n-s)**(n-i) for i in range(n+1)] for s in range(n+1)]
    for i,row in enumerate(W):
        assert sum(map(abs,row))<10**45*D*D
        for j,col in enumerate(zip(*V)):
            assert sum(a*b for a,b in zip(row,col))==D*D*n**n*(i==j)
    return W,D*D

def lower(row,col,den,grid):
    bounds=[(a*x.lo,a*x.hi) if a>=0 else (a*x.hi,a*x.lo) for a,x in zip(row,col)]
    lo=sum(t[0] for t in bounds)*grid//(Q*den)
    assert sum(t[1] for t in bounds)*grid<=(lo+2)*Q*den
    return lo

def pivots(entries,n,charge):
    # Rational Schur complements. Rounding allowance is 2n in grid units.
    it=iter(entries)
    A=[[Fraction(0)]*n for _ in range(n)]
    for i in range(n):
        for j in range(i+1):
            A[i][j]=Fraction(next(it)-((2*n+charge) if i==j else 0))
    assert next(it,None) is None
    smallest=A[0][0]
    for j in range(n):
        p=A[j][j]
        assert p>0
        smallest=min(smallest,p)
        for i in range(j+1,n):
            q=A[i][j]/p
            for l in range(j+1,i+1):A[i][l]-=q*A[l][j]
    return smallest

def middle():
    n=60
    W,den=transform(n)
    cols=list(zip(*(node(rat(7,10)+rat(j,4*n)) for j in range(n+1))))
    assert len(cols)==344 and len(cols[0])==61
    g=10**15
    minimum=[g]*4
    for row in W:
        vals=[lower(row,c,den,g) for c in cols]
        stats=vals[:2]+[pivots(vals[k:k+171],18,g//10**6) for k in [2,173]]
        minimum=list(map(min,minimum,stats))
    assert min(minimum[:2])>=263*g//10**6
    print("122 middle matrices. Minimum even/odd prices and charged Schur pivots at T=0,1, floors in 1e-15 units:")
    print(*(int(v) for v in minimum))


def polynomial(*factors):
    p=[1]
    for f in factors:
        q=[0]*(len(p)+len(f)-1)
        for i,a in enumerate(p):
            for j,b in enumerate(f):
                q[i+j]+=a*b
        p=q
    return p

def traces(d):
    # Use (X+1)^m and (X-2)^i for 2<=i<=m. These satisfy
    # 3F'(2)=mF(2) and are independent by evaluation and vanishing order.
    eps=(d-5)%2
    m=(d-5-3*eps)//2
    for i in [0]+list(range(2,m+1)):
        factors=[[-2,1]]*(1+2*eps)+[[0,4,1]]*(2+i)+[[1,1]]*eps
        factors+=([[2,0,1]]*m if i==0 else [[1,1]]*(2*(m-i)))
        c=polynomial(*factors)
        assert len(c)==d+1
        yield [z*rat(2**a,comb(d,a)).sqrt() for a,z in enumerate(c)]

def quartet():
    total=0
    for d in [5]+list(range(7,16)):
        Y=list(traces(d))
        n=len(Y)
        contact=polynomial([-2,1],*([[1,1]]*(d-1)))
        cov=[z*rat(2**a*d,comb(d,a)*2*3**d).sqrt() for a,z in enumerate(contact)]
        c=[sum(x*y for x,y in zip(cov,u)) for u in Y]
        Z=[[rat(9,20)*c[i]*c[j]-sum(x*y for x,y in zip(u,v))/40000
              for j,v in enumerate(Y)] for i,u in enumerate(Y)]
        for t,_,V in fields:
            J=range(2-t,9-t//2)
            for j in J:
                for k in J:
                    if t+j+k<d: continue
                    def amplitudes(j,k):
                        coeff={a:v*rotate(3,t+j-a,k,d-a) for (l,a),v in V.items() if l==j and a<=d}
                        return [sum((x*u[a] for a,x in coeff.items()),zero) for u in Y]
                    r,s=amplitudes(j,k),amplitudes(k,j)
                    for p,x in enumerate(r):
                        for q,y in enumerate(s):
                            Z[p][q]+=x*y
        # Same linear combination and rounding bound as in the middle test.
        packed=[lower([1],[Z[i][j]],1,10**15) for i in range(n) for j in range(i+1)]
        pivots(packed,n,0)
        total+=n
    assert total==23
    print("23 positive quartet pivots in an alternative polynomial basis.")

if __name__=='__main__':
    quartet()
    middle()
