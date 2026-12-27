#!/usr/bin/env python3
"""Independent exact checks for the narrow-cylinder row lemma in Torus_Spectator.

Run: python3 check_rows.py  (standard library, Python 3.9+).
Rebuild the reduced entries from the exchange, moment and diagonal data.
Check the finite comparisons on the entire interval 0 <= x <= 7/30 by
Bernstein coefficients, not by sampling or by importing a table of expanded
entries. Check the constants and starting cases of the analytic tail bounds.
The reflection decomposition, constrained eliminations, infinite induction
steps and passage to bounded sequences still require the argument in the note.
No other part of the torus transfer is tested here.
"""
from fractions import Fraction as F
from math import comb
from itertools import combinations_with_replacement

b = F(7, 30)
tested = 0

def check(ok, label):
    if not ok:
        raise ArithmeticError(label)

class Poly(dict):
    """Sparse polynomial in x. Exponents are nonnegative integers."""
    def __add__(self, other):
        keys = self.keys() | other.keys()
        return Poly((i, self.get(i, 0) + other.get(i, 0)) for i in keys
                    if self.get(i, 0) + other.get(i, 0))

    def __mul__(self, other):
        if not isinstance(other, Poly):
            other = m(0, other)
        out = Poly()
        for i, a in self.items():
            for j, c in other.items():
                out[i+j] = out.get(i+j, 0) + a*c
        return Poly((i, a) for i, a in out.items() if a)

    __rmul__ = __mul__

    def __sub__(self, other):
        return self + other*(-1)

    def absolute(self):
        return sum(abs(a)*b**i for i, a in self.items())

def m(i, a=1):
    check(i == int(i) and i >= 0, ('exponent', i))
    return Poly({int(i): F(a)}) if a else Poly()

def bernstein(p, label, extra=None):
    # In t=sqrt(x/b), replace x^i by b^i t^(2i). Add any powers of t.
    # t^j = sum_{i>=j} C(i,j)/C(n,j) B_{i,n}(t) on [0,1].
    global tested
    c = {2*i: a*b**i for i, a in p.items()}
    for i, a in (extra or {}).items():
        c[i] = c.get(i, 0) + a
    n = max(c, default=0)
    for i in range(n+1):
        value = sum(a*F(comb(i, j), comb(n, j)) for j, a in c.items() if j <= i)
        check(value >= 0, (label, 'negative Bernstein coefficient', i, n, value))
    tested += 1

def E(i, j):
    # Directly from the two exchanged relative lifts.
    check((i-j) % 3 == 0, 'residue')
    r, s = (2*i+j)//3, (i+2*j)//3
    check((r*r+s*s-i%2-j%2) % 4 == 0, 'parity')
    return (r*r+s*s-i%2-j%2)//4

def M(i, j):
    return m(E(i,j), 2)

def moment_ratio(i, j):
    return m(F(i*i-j*j+3*(i%2-j%2), 12), F(i*(1+i%2), j*(1+j%2)))

def diag(i):
    # Use z_0 >= 1+2 x^2, z_1 >= 2. Discard the positive tau term.
    p = i%2
    prices = (F('1.48'), F('2.11'))
    weights = ({4:680, 5:220, 8:75}, {5:800, 6:160, 9:15})[p]
    h = sum((m((abs(i)-l)**2//4, F(c,2000)/prices[(p+l)%2])
             for l,c in weights.items()), Poly())
    return h * (m(0,2) if p else m(0)+m(2,2))

def common_tail():
    # E >= |X|^2/20 - 1/2. At m=12 the ceiling is 7. Each step adds
    # >= 25/20. Strict convexity gives at most two entries per exponent.
    check(6 < F(12**2,20)-F(1,2) <= 7 and F(25,20)>1 and 2*b<1, 'tail exponent')
    check(4*b**7/(1-b) < F('.001')/4, 'common tail base')
    check(all(E(i,j+3)-2*E(i,j)+E(i,j-3) in (2,3)
              for i in range(6) for j in (i,i+3)), 'second differences')

def zero():
    def A(j,k):
        return M(3*j,-3*k)-M(3*j,3*k)
    def v(j):
        return moment_ratio(3*j,3)
    def B(j,k):
        return v(j)*A(1,k)+v(k)*A(1,j)-v(j)*v(k)*A(1,1)-A(j,k)

    # For k>=4 the smallest exponent increments are bounded below by
    # (10k+5-8j-1)/4 for A, j<=3, and (6k+3-1)/4 for v.
    check((10*4+5-8*3-1)>=4 and (6*4+3-1)>=24, 'zero increments')
    check(2/(1-b)<3 and 2/(1-3*b**6)<3, 'zero geometric sums')
    check(v(4)==m(11,2) and [E(3*j,-12) for j in (1,2,3)]==[13,9,7],
          'zero tail starts')
    tail_A = {j:m(E(3*j,-12),3) for j in (1,2,3)}
    tail_v = m(11,3)
    bernstein(m(2,2)-v(2)-v(3)-tail_v, 'v sum')
    bernstein(m(2,3)-A(1,2)-A(1,3)-tail_A[1], 'A sum')
    # A(1,j) <= v(j) for j>=4 by the factorisation in the note.
    check(36*b**13 < F('.002')/4 and F(5,4)*b**6 < F(1,8), 'zero tail corrections')
    upper = {(2,2):m(2,2), (2,3):m(4,2), (3,3):m(4,2)+m(12,30)}
    for (i,j), cost in upper.items():
        for sign in (-1,1):
            bernstein(cost+sign*B(i,j), ('zero entry', i,j,sign))
    for i, power, low, high in [(2,2,'2.25','2.11'), (3,4,'4.80','4.04')]:
        row = upper[i,i]+upper[2,3]+tail_A[i]+v(i)*tail_A[1]+tail_v*(A(1,i)+2*v(i))
        bernstein(m(power,high)-row, ('zero row',i))
        bernstein(diag(3*i)-m(power,low), ('zero diagonal',i))
        check(F(high)<F(low), 'zero margin')
    print('Class 0: odd compression, two retained rows and tail constants passed.')

core = (-4,5,-7,8)

def v(i):
    return -1*moment_ratio(i,2)

def S(i):
    return 2*v(i)+M(-1,i)+M(2,i)

def R(i,j):
    raw = M(i,j) if i!=j else Poly()
    return raw + v(i)*M(2,j)+M(2,i)*v(j)-F(1,6)*S(i)*S(j)

def mixed_tail():
    V, AB, cost = F('.00005'), F('.000002'), F('.000065')
    for i in (-10,11):
        u = F(1,2)**(abs(i)-10)
        for p, cap in [(v(i),V), (M(-1,i)+M(2,i),AB)]:
            check(min(p)>=2 and p.absolute()<=cap*u, ('mixed tail start',i))
    # The next v exponent (m=13) is 14. Thereafter its increment is
    # >= (2m+1-3)/12, and the prefactor grows by at most three.
    check(v(-13)==m(14,13) and (2*13+1-3)>=24 and 3*b*b<F(1,4),'v tail ratios')
    # For m>=13, 5m^2-16m-18 >= 36m ensures E(-1,Y), E(2,Y) >= m.
    check(5*13**2-52*13-18>0 and 10*13-52>0 and 4*b**13<AB/8,'AB tail')
    for f, tail, cap in [(v,V,'.8'), (lambda i:M(2,i),AB,'.5'), (S,2*V+AB,'2.2')]:
        check(sum(f(i).absolute() for i in core)+2*tail<F(cap), ('mixed l1',cap))
    check(V*F('.5')+AB*F('.8')+(2*V+AB)*F('2.2')/6<cost, 'mixed correction')
    # Any exponent below 6 has both magnitudes <12 by the common tail.
    small = [(i,j) for i in (-10,11) for j in range(-10,12,3) if E(i,j)<6]
    check(small==[(-10,8)] and E(-10,8)==5, 'mixed raw exceptions')
    raw = 4*b**6/(1-b)
    check(raw<F('.00085') and 2*b**5+raw<F('.00223'), 'mixed raw bounds')
    check(max(F('.00223'),2*F('.00085'),F('.001'))+cost<F('.003'), 'tau cover')
    check(F('.00223')+2*cost<F('.0024'), 'mixed core charge')

def mixed():
    mixed_tail()
    # C scaled by 10000. Test both signs of every off-diagonal directly
    # against D C D with D=diag(t,1,t,1), t=sqrt(x/b).
    C = ((4060,-4440,-16,-60),(-4440,5790,-1110,-5),
         (-16,-1110,2000,-255),(-60,-5,-255,250))
    d = (1,0,1,0)
    w = (112,100,71,104)
    for i,j in combinations_with_replacement(range(4),2):
        a,c = core[i],core[j]
        cap = {d[i]+d[j]: -F(C[i][j],10000)}
        if i==j:
            bernstein(diag(a)+R(a,a)-m(2,F('.0024')/b**2), ('mixed diagonal',a), cap)
        else:
            for sign in (-1,1):
                bernstein(sign*R(a,c), ('mixed off-diagonal',a,c,sign), cap)
    margins = [sum(a*z for a,z in zip(row,w)) for row in C]
    check(margins==[3344,2390,2688,675] and min(margins)>0, 'weighted dominance')
    print('Classes -1 and +1: reduced four-row comparison and tail constants passed.')
    print('Weighted margins of 10000 C:', margins)

if __name__ == '__main__':
    common_tail()
    zero()
    mixed()
    print(tested, 'exact polynomial inequalities certified on [0,7/30].')
