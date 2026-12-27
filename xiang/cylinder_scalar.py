"""Independent scalar proof supplement for the fermion cylinder, section 6.
Run python3 cylinder_scalar.py [path/to/checks/data.json] with assertions.
Only the three bare coefficients and the three star/price rows are used.
The matrix and infinite-tail bounds still rely on the supplied cylinder proof.
"""
from fractions import Fraction as F
from math import comb, factorial, isqrt
from pathlib import Path
import json
import sys

if not __debug__:
    raise SystemExit("Enable assertions.")
src = Path(sys.argv[1]) if len(sys.argv)>1 else Path("submission/inputs/fermionic_v1/cylinder/checks/data.json")
data = json.loads(src.read_text())
assert data["m"]==10**5 and data["pad"]==2
def cost(p,row):
    fields = sum(F(q[0],10**6)**2 for cols in data["q"] for q in cols)
    bare = F(row["tau"],10**5)*fields
    star = sum(F(z,10**5)**2 for r in row["stars"] for j,z in enumerate(r,-7) if j%2==p)
    ds = row["d"]+[0]*(32-len(row["d"]))
    pauli = sum(F(ds[abs(k)]+2,10**5) for k in range(-31,32) if k%2==p)
    return bare+star+pauli
# Machin's formula with upper and lower alternating truncations.
def arctan_partial(d,n):
    return sum(F((-1)**j,(2*j+1)*d**(2*j+1)) for j in range(n))
pi_hi = 16*arctan_partial(5,15)-4*arctan_partial(239,8)
unit=10**25
prefactor=F(isqrt((8*unit**2)//pi_hi),unit) # below 2 sqrt(2/pi)
def exp_lo(a):
    assert a>=0
    v = sum((-a/128)**j/factorial(j) for j in range(21+1))
    assert 0<v<=1
    for _ in range(7):
        v = F((v*v*unit)//1,unit)
    return v
def add(*xs):
    return [sum(t) for t in zip(*(v+[F(0)]*(max(map(len,xs))-len(v)) for v in xs))]
def scale(a,xs):
    return [a*x for x in xs]
def mul(xs,ys):
    p = [F(0)]*(len(xs)+len(ys)-1)
    for j,x in enumerate(xs):
        for k,y in enumerate(ys):
            p[j+k]+=x*y
    return p
def power(xs,n):
    y=[F(1)]
    for _ in range(n):
        y=mul(y,xs)
    return y
def bernstein(poly):
    n=len(poly)-1
    return [sum(poly[j]*F(comb(i,j),comb(n,j)) for j in range(i+1)) for i in range(n+1)]
def budget(p,l,h,d):
    # kappa=l+h*t, 0 <= t <= 1. Odd-order Taylor at a=r^2*l^2/2.
    k=[l,h]
    w=[4*(l-F(7,10)),4*h]
    wc=add([F(1)],scale(-1,w))
    price=add(*(scale(-cost(p,row),weight) for row,weight in zip(data["nodes"],[power(wc,2),scale(2,mul(w,wc)),power(w,2)])))
    terms=[]
    for r in range(2-p,13,2):
        delta=[0,r*r*l*h,F(r*r,2)*h*h]
        low=add(*(scale(F((-1)**j,factorial(j)),power(delta,j)) for j in range(d+1)))
        # Multiplication by a smaller positive prefactor also works if low<0.
        terms.append(scale(r*r*exp_lo(F(r*r,2)*l*l),low))
    return min(bernstein(add(price,scale((1-gamma)*prefactor,mul(power(k,3),add(*terms))))))
gamma=F(1028,100000)
for p in range(2):
    m=16
    h=F(1,4*m)
    vals=[budget(p,F(7,10)+h*i,h,5) for i in range(m)]
    print("parity",p,"minimum floor in 10^-12 units",min(vals)*10**12//1)
    assert min(vals)>F(6,10**6)
assert F(10347,10**6)>gamma*F(1005,1000)
assert F(1,30)>gamma
print("Positive margin after a tail below 6e-6. Conditional cylinder coefficient",gamma)

# Rebound the final displayed price in section 6.1 independently.
# This relies on the analytic prefactors (6,320,50,59) and 1e-12 alias allowance.
def exp_hi(a):
    assert a>=0
    v = sum((-a/128)**j/factorial(j) for j in range(20+1))
    assert 0<v<=1
    for _ in range(7):
        v = F((v*v*unit)//1+1,unit)
    return v
def tail(A,c,d,C):
    ratio=F(33,32)**d*exp_hi(c*65)
    assert ratio<1
    return 2*A*exp_hi(C)/(1-ratio)
a=F(17,25)**2/4
X=tail(F(9,5)*32**2+150,a/5,2,a*32**2/5)
P=tail(F(44**3,9),a/3,3,a*(32**2-36)/3)
A=sum(F(isqrt(factorial(m)*unit**2)+1,unit)*sum(F(64,5)**(m-2*j)/(2**j*factorial(j)*factorial(m-2*j)) for j in range(m//2+1)) for m in range(10))
H=tail(A,a/3,9,a*32**2/3)
err=2*(6*(X+320*P)+50*59*(H+2*P))+F(1,10**12)
print("upper price in 10^-12 units",1+err*10**12//1)
assert err<F(6,10**6)
