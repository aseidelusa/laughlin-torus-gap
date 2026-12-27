"""Floating diagnostic of the sampled fields in §§3–4 of fermion_cylinder.tex.

Usage: python3 -B cylinder_fields.py PATH_TO_INPUTS_FERMIONIC_V1_CYLINDER
Requires NumPy. Reads the supplied source and calls its arithmetic checker for
one side only. Approximations are for cross-checking, never used to bound a gap.
"""
import re
import sys
from itertools import combinations, permutations
from pathlib import Path
from math import comb, factorial as fac, pi, sqrt
from functools import lru_cache
import numpy as np

base = Path(sys.argv[1]).resolve()
sys.path.insert(0,str(base / 'checks'))
import middle

def fields_from_tex():
    source = (base/'fermion_cylinder.tex').read_text()
    block = source.split(r'\section{Integer data for the certificate}')[1]
    lines = re.findall(r'\\begin\{verbatim\}\n(.*?)\\end\{verbatim\}',block,re.S)[0]
    for field in lines.split('t=')[1:]:
        t,b,*v = map(int, field.split())
        pairs = [(j,a) for j in range(2-t,(16-t)//2+1) for a in range(2,t+j+1) if a!=3]
        assert len(v)==len(pairs)
        yield t,b/1e6,dict(zip(pairs,np.array(v)/1e6))

@lru_cache(None)
def rotate(p,j,a):
    if a<0 or a>p+j:
        return 0.
    terms = np.polynomial.polynomial.polymul(
        np.polynomial.polynomial.polypow([1.,-1.],p),
        np.polynomial.polynomial.polypow([1.,3.],j))
    return terms[a]*sqrt(comb(p+j,p)/comb(p+j,a)*3**(p-a)/4**(p+j))

def phi(x, top=16):
    h = [np.exp(-x*x/2.)/pi**.25]
    for j in range(top):
        h.append((sqrt(2)*x*h[j]-sqrt(j)*h[j-1])/sqrt(j+1))
    return np.array(h)

def momentum_state(T):
    determinants = [row for row in combinations(range(-5,6),4) if sum(row)==T]
    rng = np.random.default_rng(38017+T)
    psi = rng.normal(size=len(determinants))+1j*rng.normal(size=len(determinants))
    return dict(zip(determinants,psi/np.linalg.norm(psi)))

def jacobi_moments(k,psi):
    entries=[]
    for row,c in psi.items():
        for i in permutations(row):
            sign=(-1)**sum(a>b for a,b in combinations(i,2))
            entries.append((i,sign*c/sqrt(24)))
    coords,amplitudes=zip(*entries)
    i,j,l,r=k*np.array(coords).T
    a=phi((i-j)/sqrt(2),1)[1]*np.asarray(amplitudes)*sqrt(2*k**3)
    b=phi((i+j-2*l)/sqrt(6))
    q=phi((i+j+l-3*r)/sqrt(12))
    return [np.array([np.sum(a*b[v]*q[d-v]) for v in range(d+1)]) for d in range(17)]

def signed_quartet(fields,Y):
    val=0.
    for d,y in enumerate(Y):
        for t,_,v in fields:
            L=np.zeros((9,9),dtype=complex)
            for (j,a),co in v.items():
                if a>d:
                    continue
                for l in range(9):
                    L[j,l]+=co*y[a]*rotate(t+j-a,l,d-a)
            val-=6*np.vdot(L,L.T).real
    return val

def extractions(k,psi):
    D={}
    for row,c in psi.items():
        for i,j in combinations(range(4),2):
            s,r=row[i]+row[j],row[i]-row[j]
            spectators=tuple(x for x in row if x not in (row[i],row[j]))
            D[s,spectators]=D.get((s,spectators),0.)+c*(-1)**(i+j-1)*sqrt(2)*(2/pi)**.25*k**1.5*r*np.exp(-k*k*r*r/4)
    T={}
    h=sqrt(1.5)*k
    for (s,(x,y)),c in D.items():
        for j,l,sgn in [(x,y,1),(y,x,-1)]:
            key=s+j,l
            T[key]=T.get(key,0.)+sgn*c*sqrt(h)*phi(k*(2*j-s)/sqrt(6),9)
    return D,T

def field_integral(k,D,T,fields):
    # A fixed input momentum gives a common phase at each output determinant,
    # so integration over theta is exact at the value theta=0.
    X=np.linspace(-13.,13.,521)
    J=18
    out=np.arange(-J,J+1)
    emission=sqrt(k)*phi(k*out[None,:]-X[:,None],8)
    @lru_cache(None)
    def center(m,s):
        return sqrt(k/sqrt(m))*phi(k*s/sqrt(m)-sqrt(m)*X,7)
    total=escaped=0.
    for t,b,v in fields:
        f=np.zeros((9,len(X),len(out)),dtype=complex)
        for (s,z),vec in T.items():
            for (j,a),co in v.items():
                f[j,:,z+J]+=co*vec[a]*center(3,s)[t+j-a]
        a=np.einsum('jxk,jxl->xkl',emission,f)
        Q=a-a.transpose(0,2,1)
        for (s,(i,j)),c in D.items():
            B=c*b*center(2,s)[t]
            Q[:,i+J,j+J]+=B
            Q[:,j+J,i+J]-=B
        measure=(X[1]-X[0])/k
        total+=measure*np.sum(np.abs(Q)**2)
        escaped+=measure*(np.sum(np.abs(Q)**2)-np.sum(np.abs(Q[:,J-5:J+6,J-5:J+6])**2))
    return total,escaped

def test(k100,T):
    k=k100/100
    psi=momentum_state(T)
    fields=list(fields_from_tex())
    D,triples=extractions(k,psi)
    assert max(max(abs(a[i]) for i in (0,1,3)) for a in triples.values())<1e-13
    actual,outside=field_integral(k,D,triples,fields)
    quartet=signed_quartet(fields,jacobi_moments(k,psi))
    base_term=sum(abs(z)**2 for z in D.values())*sum(b*b for t,b,v in fields)
    chs=middle.channels(middle.load()[0])
    @lru_cache(None)
    def B(total):
        balls=middle.correction(middle.rat(k100,100),total,chs)
        return np.array([[x.lo/middle.BASE for x in row] for row in balls])
    def predicted(sign):
        return base_term+quartet-sum(np.vdot(y,B(sign*s%3)@y).real for (s,z),y in triples.items())
    error=abs(actual-predicted(1))
    print('kappa %.2f T %+d S %.9f R %+.9f error %.3g reversed phase %.3g emitted outside %.3g' %
          (k,T,actual,quartet,error,abs(actual-predicted(-1)),outside))
    assert error<2e-12

for k100,T in [(70,1),(84,-2),(95,1),(95,-2)]:
    test(k100,T)
