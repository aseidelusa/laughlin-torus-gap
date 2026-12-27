"""Rational checks of the auxiliary constants on p. 6. Standard library only.
The inequalities about functions and operators are proved in the report.
"""
from fractions import Fraction as F
from math import factorial

if not __debug__:
    raise ValueError("Use an interpreter with assertions enabled")

def exp_lower(r):
    return sum(F(r)**i/factorial(i) for i in range(31))

def check():
    flux=10**240
    delta=F(1,10**20)
    assert flux*delta**12==1
    # Upper bound on |L_p-1| from the Poisson series when kappa<=1.
    assert 18/exp_lower(F(9,2))/(1-4/exp_lower(F(27,2))) < F(21,100)
    # With pi>3, the pointwise frame cost is < 2 by a geometric tail.
    assert 1+2/(exp_lower(9)-1)<2
    assert 1+4*2/F(79,100)<5000
    # An envelope of 10 is ample by max_x x exp(-x^2/8) <= 2 and e<3.
    assert 4<100*F(79,100) and 2*3<10
    # Gaussian majorants, using pi<4, e>2.
    assert 10*(1+6)<=70 and 10*8*(1+8)<1000
    assert 70**2<5000
    # Completing the square gives 100(1+2 sqrt(pi)) < 500.
    # e^{-M/16} <= 16/M suffices, also for the geometric sum.
    assert F(16,flux)<F(1,2)
    assert 2*500*2<=2000 and F(2000*16,flux)<delta
    # Ramp bounds from 30 u^2(1-u)^2 and 60 u(1-u)|1-2u|.
    assert F(30,16)<2 and F(60,4)==15
    h=lambda u:1-10*u**3+15*u**4-6*u**5
    assert h(F(1,2))==F(1,2) and h(F(2,5))<F(7,10)
    assert F(1,5)*F(1,2)**6*(1-F(7,10)**2)>F(1,1000)
    assert F(2*15+2*2**2,8)*1000<5000
    assert F(6*15+30*2**2,2)*2*70*1000<10**8
    # b<=1e4 delta(1+sqrt(E)), hence b<=1.5e4 delta(1+E).
    assert 5000**2*delta<10**4
    young=2001*2*10**8
    remainder=young+(1+2*5000)*15000+2*10**8+1+2
    assert 2*remainder<10**12
    g=F('.0102')
    assert min(F('.010347')/F('1.005'),F('.01')+F('.00025')/F('1.1'),F(1,30))>g
    low,high=g/2,F('.0101')
    left=min(x*(g-x) for x in [low,high])
    right=10**12*delta*(1+high)
    assert left>right
    assert high/(1+delta)>F(1,100)
    print("Rational scalar checks passed for M >= 10^240.")
    print("Error coefficient after division by A6 at most", 2*remainder)
    print("Minimum left and maximum right on the excluded interval:",left,right)
    print("Assumes the analytic estimates and the cylinder gap in the review.")

if __name__=='__main__':
    check()

