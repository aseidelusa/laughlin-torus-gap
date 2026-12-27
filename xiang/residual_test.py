"""Exact reconstruction of Spectator (8) by Euler operator and interpolation."""
from fractions import Fraction as F
from math import comb
if not __debug__:
    raise SystemExit("Keep assertions enabled.")

def product(f,g):
    out=[F(0)]*(len(f)+len(g)-1)
    for i,c in enumerate(f):
        for j,d in enumerate(g):
            out[i+j]+=c*d
    return out

def evaluate(poly,x):
    v=F(0)
    for u in reversed(poly):
        v=v*x+u
    return v

def numerator(coef):
    # Sum G(k) t^k = G(t d/dt)(1/(1-t)) = P(t)/(1-t)^13.
    G=[F(-2)]+[-2*c for c in coef]
    for zero in [1,7,8,12,13,19,28,29]:
        G=product(G,[1,-F(1,zero)])
    P=[G[-1]]
    for r,b in enumerate(G[-2::-1],1):
        new=[b*(-1)**i*comb(r,i) for i in range(r+1)]
        for j,c in enumerate(P):
            new[j]+=j*c
            new[j+1]+=(r-j)*c
        P=new
    return P

def amplitude(coef):
    P=numerator(coef)
    def R(z):
        u=F(2*z+1,2*z+4)
        star=F(2,z+2)*evaluate(P,u)/(1-u)**13
        y=F(2+z,3)
        return F(2,3)*(F('0.212741')*y**9+F('0.002580')*y**25)-star
    vals=[F(0)]*26
    for i in range(26):
        f=[R(i)]
        for j in range(26):
            if j!=i:
                f=product(f,[F(-j,i-j),F(1,i-j)])
        vals=[a+b for a,b in zip(vals,f)]
    assert all(evaluate(vals,i)==R(i) for i in range(26,29))
    return vals

coeffs=[F(x) for x in ('.4811912','.0439389','.0199780','-.0011839')]
r=amplitude(coeffs)
s=amplitude([round(x,6) for x in coeffs])
for arr,expected in [(r,[1]),(s,[1,3,4,9,12])]:
    neg=[k for k,a in enumerate(arr) if a<0]
    print('negative indices',neg)
    assert neg==expected
for q in (1,3,4,7,9,10,12):
    print(f'q={q:2d}   printed {float(r[q]): .12g}   6 decimals {float(s[q]): .12g}')
assert all(F(2,10**9)<r[q]<F(5,10**8) for q in (3,4,7,9,10,12))
print('r12 exact',r[12])
print('r12 perturbed',s[12])
