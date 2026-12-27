"""Changed arithmetic for the 1/90 variant of Torus_Spectator, Sections 4-5.
Run with Python 3.9+ and assertions enabled. No imports from the repository.
The analytic argument and the finite-flux verification are separate inputs.
"""
from fractions import Fraction as F
from math import comb, factorial, prod
from itertools import combinations_with_replacement

if not __debug__:
    raise RuntimeError("Enable assertions")
b = F(".234")
pi0, rt3 = F("3.14159"), F("1.73205")
cut = F("1.4525")
def exp_low(x):
    assert x>=0
    return sum(x**i/factorial(i) for i in range(65))

def em(x): return 1/exp_low(x)
def theta(x): return 2*em(x/4)/(1-em(3*x/4))

def wide():
    # The residual signs and radial monotonicity use the unchanged certificate.
    def G(k):
        return -2*prod(1-F(k,r) for r in [1,7,8,12,13,19,28,29])*(
            1+F(".4811912")*k+F(".0439389")*k**2+F(".0199780")*k**3-F(".0011839")*k**4)
    def lag(j,x): return sum(comb(j,i)*(-x)**i/factorial(i) for i in range(j+1))
    a=[sum((-1)**(j-i)*comb(j,i)*G(i) for i in range(j+1)) for j in range(13)]
    w=F(".212741")+F(".002580")
    gamma=-1-2*sum(a)-w
    X,Y=F('13.589'),F('45.10')
    assert exp_low(cut)*b>1 and 2*pi0**2/cut>X>F('13.55')
    assert 64*pi0**2/14>Y
    P=sum(c*lag(j,X) for j,c in enumerate(a))
    J=F(".037679")
    assert P>0 and em(X/4)+2*P*em(3*X/4)<J
    assert (1+theta(X))*(1+theta(Y))<F("1.07")
    frame=(1+theta(2*X))*(1+theta(2*Y))
    assert frame<F("1.003") and 4*w*frame<F(".93")
    d=gamma-2*J-3*em(X)/(1-em(5*X/4))-F(3,2)*theta(Y)*(1+theta(X))-w*(frame-1)
    assert d>F(".01196") and 90*F(".01196")>F("1.07")
    print("Wide first interval: tag coefficient > 0.01196, both ratios > 1/90")

def narrow():
    U=1+3*b*b
    assert U==F("1.164268") and 4*b<1 and 2*b**6<1
    assert 1+2*b+2*b**4/(1-b**5)<F("1.48")
    assert 2+2*b**2+2*b**6/(1-b**6)<F("2.11")
    assert 2*U*b**7/(1-b**24)<F(".0001") and U+F(".0001")<F("1.165")
    assert 2*F("1.48")*b**15/(1-b**48)<F(".000001")
    alias=2*b**31/(1-b**256)
    assert alias<F(".000000001") and (1+U*alias)/(1-F(".000001"))<F("1.00001")
    assert (F(".975")+F("1.48")*F(".008"))*F("1.00001")<F(".9869")
    assert 90*F(".013")>F("1.165")
    print("Narrow branch: metric, occupation, aliases and conversion passed")

def zero():
    # Appendix A, (20), and the reflection-odd elimination
    assert 4*b**7/(1-b)<F(".001")/4 and 2*b<1
    assert 2/(1-b)<3 and 2/(1-3*b**6)<3
    assert 36*b**13<F(".002")/4 and F(5,4)*b**6<F(1,8)
    assert 1+3*b**4+3*b**9<2 and 2+2*b**4+3*b**11<3
    assert b**2*(1+b**4)<1 and b**4*(1+3*b**4)<1
    # The divided row bounds increase, and the divided diagonal bounds
    # decrease on (0,b]. For d9 we retain only the constant and x^2 terms.
    assert 2+2*b**2+3*b**7+15*b**11<F('2.11')
    assert 4+30*b**8+3*b**3+33*b**13<F('4.04')
    assert (F(22,422)+F(755,2960)*b)*(1+2*b*b)/b**2>F('2.25')
    assert (F(15,1480)+F(16,211)*b*b)/b**4>F('4.76')
    print("Reflection class: both rows and all tail margins passed")

# A polynomial is a list of (coefficient, power of x). Keep repeated powers.
def E(i,j):
    assert (i-j)%3==0
    q,r=divmod(5*i*i+8*i*j+5*j*j-9*(i%2+j%2),36)
    assert r==0 and q>=0
    return q
def M(i,j): return [(F(2),E(i,j))]
def v(i):
    q,r=divmod(i*i+3*(i%2)-4,12)
    assert r==0
    return [(F(-i*(1+i%2),2),q)]
def scale(p,s): return [(c*s,j) for c,j in p]
def mul(p,q): return [(c*d,i+j) for c,i in p for d,j in q]
def AB(i): return M(-1,i)+M(2,i)
def S(i): return scale(v(i),2)+AB(i)
def R(i,j):
    return ((M(i,j) if i!=j else [])+mul(v(i),M(2,j))+mul(v(j),M(2,i))
            +scale(mul(S(i),S(j)),F(-1,6)))
def cost(p):
    return sum(abs(sum(c for c,h in p if h==j))*b**j for j in {h for _,h in p})
I=(-4,5,-7,8)
def mixed_tail():
    V,T,H=F(".00005"),F(".000002"),F(".000065")
    for i in (-10,11):
        assert min(j for _,j in v(i)+AB(i))>=2
        assert cost(v(i))<=V/2**(abs(i)-10) and cost(AB(i))<=T/2**(abs(i)-10)
    assert v(-13)==[(13,14)] and 3*b*b<F(1,4)
    assert 4*b**13<T/8 and 5*13**2-52*13-18>0
    for f,e,u in [(v,V,'.8'),(lambda i:M(2,i),T,'.5'),(S,2*V+T,'2.2')]:
        assert sum(cost(f(i)) for i in I)+2*e<F(u)
    assert V*F('.5')+T*F('.8')+(2*V+T)*F('2.2')/6<H
    assert [(i,j,E(i,j)) for i in (-10,11) for j in range(-10,12,3) if E(i,j)<6]==[(-10,8,5)]
    raw=4*b**6/(1-b)
    assert raw<F('.00086') and 2*b**5+raw<F('.00227')
    assert max(F('.00227'),2*F('.00086'),F('.001'))+H<F('.003')
    assert 2*b**5+raw+2*H<F('.0024')
    print("Mixed tail: charge < 0.0024 z^2 per retained row")

def diag(i):
    p=i%2
    prices=(F('1.48'),F('2.11'))
    weights=({4:680,5:220,8:75},{5:800,6:160,9:15})[p]
    h=[(F(c,2000)/prices[(p+l)%2],(abs(i)-l)**2//4) for l,c in weights.items()]
    return mul(h,[(2,0)] if p else [(1,0),(2,2)])

def bern(p,a,k):
    # Require p(b*t^2)+a*t^k >= 0 for all 0 <= t <= 1.
    q=[(c*b**j,2*j) for c,j in p]+[(a,k)]
    n=max(j for _,j in q)
    for i in range(n+1):
        assert sum(c*F(comb(i,j),comb(n,j)) for c,j in q if i>=j)>=0

def mixed():
    C=((4060,-4444,-16,-61),(-4444,5790,-1115,-5),
       (-16,-1115,2000,-258),(-61,-5,-258,250))
    w=(112,100,71,104)
    d=(1,0,1,0)
    for i,j in combinations_with_replacement(range(4),2):
        assert C[i][j]==C[j][i] and (i==j or C[i][j]<0)
        a,k=F(-C[i][j],10000),d[i]+d[j]
        r=R(I[i],I[j])
        if i==j:
            bern(diag(I[i])+r+[(-F('.0024')/b**2,2)],a,k)
        else:
            bern(r,a,k)
            bern(scale(r,-1),a,k)
    margins=[sum(y*z for y,z in zip(row,w)) for row in C]
    assert margins==[2840,1587,1876,350]
    print("16 mixed Bernstein inequalities passed; 10000 C w =",margins)

if __name__=="__main__":
    wide()
    narrow()
    zero()
    mixed_tail()
    mixed()
    assert 90*F('.38')**2>9
    print("Small-flux conversion and all changes for 1/90 passed")
