#!/usr/bin/env python3
"""Exact checks for 'Closing the cylinder in the spectator proof'.
Python 3.9+, standard library. This checks the finite arithmetic, conditional
on the analytic lemmas and the kernel count detailed in the note.
Pass --diagnostic to also reproduce the non-rigorous numerical shear
cross-check. Only this optional diagnostic uses NumPy and SciPy.
"""
from math import factorial as fac, comb, gcd, prod
from itertools import combinations_with_replacement as tuples
from fractions import Fraction as Q
from collections import Counter

def require(x, label):
    if not x:
        raise ArithmeticError(label)

def words(m,n):
    for w in tuples(range(m),n):
        yield tuple(w.count(i) for i in range(m))

def weight(w):
    return prod(fac(a) for a in w)

def total(w):
    return sum(i*a for i,a in enumerate(w))

def independent(w):
    return all(w[i]+w[i-1] <= 1 for i in range(len(w)))

def matrix_data(m,n,t):
    # Unnormalized monomials, norm squared w! . Keep the complement
    # of the independent words. Two tags per spectator occupation.
    cols = [w for w in words(m,n) if total(w)%m == t and not independent(w)]
    index = {w:i for i,w in enumerate(cols)}
    rows = []
    for v in words(m,n-2):
        s0 = (t-total(v))%m
        for s in (s0,s0+m):
            terms = []
            for r in range(s%2,6,2):
                i,j = (s+r)//2%m, (s-r)//2%m
                u = list(v)
                u[i] += 1
                b = u[i]
                u[j] += 1
                b *= u[j]
                w = tuple(u)
                if w in index:
                    terms.append((index[w],r*r//4,b*(2 if r else 1)))
            rows.append(((2//(1+s%2))*weight(v),terms))
    return list(map(weight,cols)),rows

def gaussian_powers(x,y):
    # 20^6 times ((x+iy)/20)^j, 0<=j<=6
    a,b = 1,0
    result = []
    for j in range(7):
        result.append((a*20**(6-j),b*20**(6-j)))
        a,b = x*a-y*b,x*b+y*a
    return result

def positive(A):
    # Fraction-free elimination on the upper triangle over Gaussian integers.
    # Successive pivots are the real leading principal minors.
    den = 1
    for k,row in enumerate(A):
        p,z = row[k]
        if p<=0 or z:
            return False
        for i in range(k+1,len(A)):
            a,b = row[i]
            for j in range(i,len(A)):
                c,d = row[j]
                e,f = A[i][j]
                R,rr = divmod(p*e-a*c-b*d,den)
                I,ri = divmod(p*f-a*d+b*c,den)
                require(rr==ri==0,'non-exact Bareiss division')
                A[i][j] = R,I
        den = p
    return True

def test(cols,rows,x,y):
    # 4 * 20^12 times (Gram form minus 49/100 times the input metric).
    q = gaussian_powers(x,y)
    A = [[(0,0) for _ in cols] for _ in cols]
    for i,w in enumerate(cols):
        A[i][i] = (-49*(4*20**12//100)*w,0)
    for h,entries in rows:
        for i,k,u in entries:
            a,b = q[k]
            for j,l,v in entries:
                if j<i:
                    continue
                c,d = q[l]
                e,f = A[i][j]
                A[i][j] = e+h*u*v*(a*c+b*d),f+h*u*v*(a*d-b*c)
    return positive(A)

def small():
    counts = Counter()
    grid = [(i,j) for i in range(10) for j in range(5) if i*i+j*j<=100]
    for m,n in [(4,3),(5,3),(6,3),(6,4),(7,3),(7,4)]:
        for t in range(gcd(m,n)):
            cols,rows = matrix_data(m,n,t)
            for x,y in grid:
                require(test(cols,rows,x,y),(m,n,t,x,y))
                counts[len(cols)] += 1
            print("M=%d N=%d T=%d  dimension %2d, %d exact tests passed"%
                  (m,n,t,len(cols),len(grid)),flush=True)
    print("Total matrices:",sum(counts.values()),"by dimension:",dict(counts))

def poly(k):
    f=1+Q(4811912*k+439389*k**2+199780*k**3-11839*k**4,10**7)
    return -2*f*prod(1-Q(k,r) for r in (1,7,8,12,13,19,28,29))
def data():
    a=[sum((-1)**(j-i)*comb(j,i)*poly(i) for i in range(j+1)) for j in range(13)]
    w9,w25 = Q(".212741"),Q(".002580")
    w=w9+w25
    gamma=-1-2*sum(a)-w
    r=[-sum(Q(4*comb(j,q)*2**q,3**(j+1))*a[j] for j in range(q,13))
       +sum(Q(2*comb(p,q)*2**(p-q),3**(p+1))*wt for p,wt in ((9,w9),(25,w25)) if p>=q)
       for q in range(26)]
    P=[(-1)**i*sum(aj*comb(j,i) for j,aj in enumerate(a))/fac(i) for i in range(13)]
    return r,w,gamma,P
def shift(P,b):
    return [sum(p*comb(i,j)*b**(i-j) for i,p in enumerate(P) if i>=j) for j in range(len(P))]

def exp_lower(x):
    require(x>=0,'exponential argument')
    return sum(x**j/fac(j) for j in range(65))

def em(x):
    return 1/exp_lower(x)

def C(x):
    return 2*em(x/4)/(1-em(3*x/4))

def wide():
    r,w,gamma,P=data()
    require(poly(0)==-2 and all(poly(k)>=0 for k in range(1,31)),'G signs')
    # At 30 all forward differences are positive, so the sign persists.
    require(all(sum((-1)**(j-i)*comb(j,i)*poly(30+i) for i in range(j+1))>0
                for j in range(13)), 'G tail')
    require(all(a>=0 or q==1 for q,a in enumerate(r)), 'residual signs')
    require(gamma>Q('.087846'),'constant')
    for q in (3,4,7,9,10,12):
        require(Q(2,10**9)<r[q]<Q(5,10**8),'small residuals')
    h=Q('13.55')
    v=shift(P,h)+[0]
    for j in range(13):
        c=2**j*fac(j)
        require(abs(2*c*v[j])<exp_lower(h/2)/2, 'J size')
        require(8*c*((j+1)*v[j+1]-3*v[j]/4)<exp_lower(h/2), 'J derivative')
    for X,Y,jmax,dmin in [('13.55','45.10','.037953','.01140'),
                          ('14','37.15','.034769','.01760'),
                          ('17','21.76','.016552','.04120')]:
        x,y=Q(X),Q(Y)
        p=shift(P,x)[0]
        require(p>0 and em(x/4)+2*p*em(3*x/4)<Q(jmax),'J endpoint')
        gram=(1+C(x))*(1+C(y))-1
        frame=(1+C(2*x))*(1+C(2*y))
        d=gamma-2*Q(jmax)-3*em(x)/(1-em(5*x/4))-Q(3,2)*C(y)*(1+C(x))-w*(frame-1)
        require(d>Q(dmin) and gram<Q('.07') and frame<Q('1.003') and
                4*w*frame<1-gram,'wide margins')
        print('X >=',X,'and Y >=',Y,'wide coefficient >',dmin)
    pi=Q('3.14159')
    require(2*pi*pi/Q('1.456')>=h and 64*pi*pi/14>Q('45.10') and
            64*pi*pi/17>Q('37.15') and 4*pi*Q('1.73205')>Q('21.76'),'geometry')
    require(exp_lower(Q('1.456'))>Q(30,7),'branch overlap')
    require(Q('.0114')/Q('1.07')>Q('.0106'),'wide conversion')

def narrow():
    b=Q(7,30)
    U=1+3*b*b
    require(U<Q('1.164') and 2*b**6<1,'scale')
    require(1+2*b+2*b**4/(1-b**5)<Q('1.48') and
            2+2*b**2+2*b**6/(1-b**6)<Q('2.11'),'occupations')
    # Replace nonintegral exponents by smaller integers on the upper bounds.
    require(2*U*b**7/(1-b**24)<Q('.0001'),'narrow Gram')
    require(2*Q('1.48')*b**15/(1-b**48)<Q('.000001'),'norm error')
    tail=2*b**31/(1-b**256)
    require(tail<Q('.000000001') and (1+U*tail)/(1-Q('.000001'))<Q('1.00001'),'alias')
    require((Q('.975')+Q('1.48')*Q('.008'))*Q('1.00001')<Q('.9869'),'charges')
    require(Q('.013')/Q('1.165')>Q('.0106'),'thin conversion')
    print('Narrow transfer passed (using the supplied row lemma).')

def interpolation():
    require(exp_lower(Q('1.73205')*Q('3.14159')/7)>Q(100,46),'radius')
    require(Q('1.73205')*exp_lower(Q(1))*Q('.225')>1,'imaginary extent')
    x=Q(1,2)
    require((1+2*(x+x**4+x**9/(1-x**7)))**2+2*(1+x**2+x**6/(1-x**6))**2<9,
            'uniform pair norm')
    require(9+2*(1+6*x**5)**2<Q('3.45')**2,'polynomial derivative')
    require(Q('2.45')*(Q('3.45')*Q('1.415')/40+2*x**9/(1-x**3))<Q('.32'),
            'interpolation error')
    require(Q('.38')**2/9>Q('.0106'),'small flux comparison')

def fermions():
    x=Q(1,16)
    require(6*x*x+4*x**3+10*x**6/(1-3*x)<Q('.025'),'fermion pair tail')
    require((1-Q('.025')/Q('1.414'))**2>Q('.964') and
            (1+Q('.025')/Q('1.414'))**2<Q('1.036'),'fermion metric')
    def test(c,cut,b,f,bound):
        val=Q(0)
        for j in range(-11,12):
            if j%3!=c%3 or abs(j)<=cut:
                continue
            d=2-j%2
            e=Q(j*j+3*d*d,12)-b
            require(e.denominator==1,'integer exponent')
            val+=abs(f(Q(j)))*d*x**int(e)
        require(val+Q('.000002')<Q(bound),'moment bound')
    require(4*12**3*x**8/(1-Q(1,100))<Q('.000002'),'moment tail')
    test(0,3,1,lambda j:1,'.002')
    test(0,3,1,lambda j:j/3,'.003')
    test(0,6,4,lambda j:j*(j*j-9)/324,'.002')
    test(-1,2,Q(1,3),lambda j:(j-2)/3,'.021')
    test(-1,2,Q(4,3),lambda j:(j+1)/6,'.127')
    test(-1,5,Q(7,3),lambda j:(j**3-3*j-2)/108,'.013')
    loss=2*Q('.002')+Q('.003')**2/2+Q('.002')**2
    loss+=2*(Q('.021')**2+Q('.127')**2+Q('.013')**2)
    require(Q('.964')-(Q('4.025')**2-16)-loss>Q('.72'),'thin fermion gap')
    require(Q('.72')/Q('1.036')>Q(2,3),'fermion conversion')
    print('Fermionic thin estimates passed.')

def diagnostic():
    # Independent floating-point check, excluded from all inequalities.
    from math import pi,sqrt
    from itertools import permutations
    import numpy as np
    from scipy.special import eval_hermite,eval_laguerre, factorial, comb
    def phi(k,r):
     return eval_hermite(k,r)*np.exp(-r*r/2)/(pi**.25*sqrt(2.**k*factorial(k)))
    for M,kap,b in [(5,.81,.41),(6,.95,-.34),(7,1.19,.49),(8,1.01,0)]:
     Y=2*pi/kap;L=M*kap;d=b*Y;eta=kap*d/M; a=kap*sqrt(2);h=kap*sqrt(1.5)
     g=np.random.default_rng(1)
     raw=g.normal(size=(M,)*3)+1j*g.normal(size=(M,)*3)
     F=sum(raw.transpose(p) for p in permutations(range(3)))
     F/=np.linalg.norm(F)
     m,l=np.mgrid[-15:16,-15:16]
     u=((m*L)**2+(l*Y+m*d)**2)/2
     gee=exx=moment=0.
     for k in [0,1,2,6,12]:
      W=np.zeros((M,M,2*M),complex)
      gram=np.zeros((2*M,2*M),complex)
      for s in range(2*M):
       i=np.arange(-40,41)
       r=2*i-s
       np.add.at(W[:,:,s],(i%M,(s-i)%M),a**.5*phi(k,kap*r/sqrt(2))*np.exp(1j*eta*r**2/4))
       np.add.at(gram[s], (s+m*M)%(2*M), np.exp(-2j*pi*l*(s/2+m*M/4)-u/4)*eval_laguerre(k,u/2))
      gee=max(gee,np.max(abs(gram-W.reshape(-1,2*M).conj().T@W.reshape(-1,2*M))))
      if k==0:
       Fi=np.einsum("abs,abc->sc",W.conj(),F).ravel()
       im=np.max(abs(gram.imag))
      S=np.einsum('abs,act->sctb',W.conj(),W).reshape(2*M*M,-1)
      fold=np.zeros_like(S)
      for T in range(3*M):
       j=T//3+np.arange(-40,41);X=3*j-T
       idx=(T-j)%(2*M)*M+j%M
       q=np.exp(-1j*eta*X**2/12);x,y=np.meshgrid(h*X/3,h*X/3,indexing='ij')
       val=a*phi(k,-(x+2*y)/sqrt(3))*phi(k,-(2*x+y)/sqrt(3))
       np.add.at(fold,(idx[:,None],idx[None,:]),val*q.conj()[:,None]*q[None,:])
       if k==0:moment=max(moment,abs(sqrt(h)*phi(1,h*X/3)@(q*Fi[idx])))
      exx=max(exx,np.max(abs(S-fold)))
     print(M,kap,b,'gram',gee,'swap',exx,'moment',moment,'imaginary G0',im)

if __name__=='__main__':
    wide()
    narrow()
    fermions()
    interpolation()
    small()
    print('All exact checks passed.')
    import sys
    if '--diagnostic' in sys.argv:
        diagnostic()
