"""Independent arithmetic checks for Torus_Spectator, no project imports.

Use OPENBLAS_NUM_THREADS=1 python3 spectator_check.py with NumPy.
Floating point proposes a change of basis for the small matrices.
Every acceptance test is then performed on exact integers or fractions.
"""
from itertools import combinations_with_replacement, product
from math import factorial, comb, prod
from fractions import Fraction as Q
import numpy as np

def check(test, msg):
    if not test:
        raise ArithmeticError(msg)

def occ(M, N, T):
    for indices in combinations_with_replacement(range(M), N):
        if sum(indices)%M != T:
            continue
        if all((indices[(i+1)%N]-indices[i])%M > 1 for i in range(N)):
            continue
        yield tuple(indices.count(j) for j in range(M))

def wt(w):
    return prod(factorial(k) for k in w)

def structure(M,N,T):
    # Basis prod (a_i^dag)^w_i/w_i! has squared norm 1/w!.
    # Every ordered removal has amplitude 1 in this basis.
    basis = list(occ(M,N,T))
    rows = {}
    for column,w in enumerate(basis):
        for i,j in product(range(M), repeat=2):
            v = list(w)
            v[i] -= 1
            v[j] -= 1
            if min(v)<0: continue
            for r in range(-5,6):
                if (i-j-r)%M: continue
                s=(2*i-r)%(2*M)
                rows.setdefault((s,tuple(v)),[]).append((column, (r*r-s%2)//4))
    # Multiply H' - (.49 times input metric) by 4*N!*20^12.
    D=[(4*factorial(N)//wt(w))*20**12 for w in basis]
    data = [(2*factorial(N)//((1+s%2)*wt(v)),row) for (s,v),row in rows.items()]
    return D,data

def gram(D, data, x, y):
    n=len(D)
    A=np.zeros((n,n),dtype=object)
    B=np.zeros_like(A)
    for i,d in enumerate(D):
        A[i,i]=-49*d//100
    powers=[(1,0)]
    for k in range(6):
        u,v=powers[-1]
        powers.append((x*u-y*v,y*u+x*v))
    powers=[(u*20**(6-k),v*20**(6-k)) for k,(u,v) in enumerate(powers)]
    for h,row in data:
        for i,k in row:
            a,b=powers[k]
            for j,m in row:
                c,d=powers[m]
                A[i,j]+=h*(a*c+b*d)
                B[i,j]+=h*(a*d-b*c)
    return A, B

def positive(A,B,D):
    # Propose C via inverse Cholesky, then round. The approximation has no
    # bearing on the proof, since C* (A+iB) C is proved positive exactly.
    scale=max(D)
    G=(np.asarray(A,dtype=float)+1j*np.asarray(B,dtype=float))/scale
    fact=np.linalg.cholesky(G)
    C=np.linalg.inv(fact.conj().T)
    def integral(X):
        return np.array([[int(round(1024*t)) for t in row] for row in X],dtype=object)
    X=integral(C.real)
    Y=integral(C.imag)
    # object arrays only, explicitly check integer types and Hermiticity.
    E=A@X-B@Y
    F=A@Y+B@X
    R=X.T@E+Y.T@F
    I=X.T@F-Y.T@E
    check(all(type(v) is int for C in (R,I) for v in C.flat),'integer arithmetic')
    check((R.T==R).all() and (I.T==-I).all(),'Hermiticity')
    # |a+ib| <= |a|+|b|. Strict diagonal dominance certifies C* G C > 0,
    # forcing full rank of C and positivity of G.
    margin=min(2*R.diagonal()-(abs(R)+abs(I)).sum(axis=1))
    check(margin>0,'diagonal dominance')
    return Q(margin,scale*1024**2)

def small():
    counts={}
    for M in range(4,8):
        for N in range(3,M//2+2):
            margins=[]
            for T in range(M):
                D,data=structure(M,N,T)
                for x,y in product(range(10),range(5)):
                    A,B=gram(D,data,x,y)
                    margins.append(positive(A,B,D))
                    counts[len(D)]=counts.get(len(D),0)+1
            print(f'M={M}, N={N}, {len(margins)} blocks, min scaled dominance {float(min(margins)):.6f}',flush=True)
    check(sum(counts.values())==1750, 'all momenta')
    print('Counts by dimension:',counts)

def G(k):
    return (Q(-2)*prod(1-Q(k,i) for i in [1,7,8,12,13,19,28,29])
             *(1+Q(".4811912")*k+Q(".0439389")*k**2+Q(".0199780")*k**3-Q(".0011839")*k**4))

def moment_sums(x):
    # Compute sum_k G(k) binom(k,j) x^k using the ordinary generating
    # function F(X)=P(X)/(1-X)^13 and derivatives at x, no Newton basis.
    a=[sum((-1)**(i-k)*comb(13,i-k)*G(k) for k in range(i+1)) for i in range(13)]
    q=[sum(a[m]*comb(m,r)*x**(m-r) for m in range(r,13)) for r in range(13)]
    return [x**j*sum(q[r]*comb(12+j-r,j-r)/(1-x)**(13+j-r)
                     for r in range(min(j,12)+1)) for j in range(27)]

def wide():
    w={9:Q(".212741"),25:Q(".002580")}
    T=moment_sums(Q(1,4))
    star=[-Q(-1,2)**q*sum((-3)**j*comb(q,j)*T[j] for j in range(q+1)) for q in range(27)]
    check(all(u==0 for u in star[13:]),"high oscillator terms")
    residuals=[u+sum(Q(2,3)*v*comb(p,q)*Q(1,3)**q*Q(2,3)**(p-q) for p,v in w.items() if p>=q)
               for q,u in enumerate(star)]
    check([i for i,y in enumerate(residuals) if y<0]==[1],'forbidden level')
    print('Residual q=1:',float(residuals[1]))
    print('Residuals q in 3,4,7,9,10,12:',[float(residuals[i]) for i in (3,4,7,9,10,12)])
    U=moment_sums(Q(1,2))
    gamma=1-2-U[0]-sum(w.values())
    check(gamma>Q(".087846"),'gamma')
    print("Wide gamma:",float(gamma))
    # Recover P_* as (e^(u/2)/2) sum_k 2^-k G(k) L_k(u/2).
    radial=[sum((-1)**j*U[j]*comb(m,j) for j in range(m+1))/(2**(m+1)*factorial(m)) for m in range(27)]
    check(all(r==0 for r in radial[13:]),'radial degree')
    def expmin(x):
        return sum(x**j/factorial(j) for j in range(61))
    def em(x):
        return 1/expmin(x)
    h=Q('13.55')
    v=[sum(radial[m]*comb(m,j)*h**(m-j) for m in range(j,13)) for j in range(14)]
    for j in range(13):
        check(abs(v[j])*2**(j+2)*factorial(j)<expmin(h/2), 'radial sign')
        check(((j+1)*v[j+1]-3*v[j]/4)*8*2**j*factorial(j)<expmin(h/2), 'radial derivative')
    def theta(x):
        return 2*em(x/4)/(1-em(3*x/4))
    for aa,bb,cut in [('13.55','45.10','.0114'),('14','37.15','.0176'),('17','21.76','.0412')]:
        a,b=Q(aa),Q(bb)
        p=sum(v*a**j for j,v in enumerate(radial))
        check(p>0, 'endpoint sign')
        norm=(1+theta(a))*(1+theta(b))-1
        frame=(1+theta(2*a))*(1+theta(2*b))
        value=gamma-sum(w.values())*(frame-1)-3*em(a)/(1-em(5*a/4))-Q(3,2)*theta(b)*(1+theta(a))-2*(em(a/4)+2*p*em(3*a/4))
        check(norm<Q(".07") and frame<Q("1.003") and value>Q(cut),'wide comparison')
        print(aa,bb,'tag lower',float(value),'Gram deviation upper',float(norm),'frame upper',float(frame))

def direct_fermion():
    # Enumerate ordered retained lift pairs and check all signs.
    pair=[-2,-1,1,2]
    exchange={(r-2*s,s-2*r): (-1 if r*s>0 else 1) for r,s in product(pair,repeat=2)}
    expect={}
    def cross(x,y,sg):
        expect[x,y]=expect[y,x]=sg
    for s in (1,-1):
        cross(3*s,0,-1)
        cross(s,s,-1)
        cross(s*2,s*2,-1)
        cross(-4*s,5*s,1)
    cross(-3,3,1)
    cross(-6,6,1)
    check(expect==exchange,'leading signs')
    d=lambda j: 2-j%2
    e=lambda j: Q(j*j+3*d(j)**2,12)
    x=Q(1,16)
    check(Q(13,12)**3*x**2<Q(1,100),'infinite moment ratio')
    check(6*x*x+4*x**3+10*x**6/(1-3*x)<Q('.025'),'insertion tail')
    rows=[
        (0,[1,0,0],1,1,{-3:1,3:1,0:2}),
        (0,[0,1,0],3,1,{-3:-1,3:1}),
        (0,[0,-9,1],324,4,{-6:-1,6:1}),
        (-1,[-2,1,0],3,Q(1,3),{-1:-1}),
        (-1,[1,1,0],6,Q(4,3),{2:1}),
        (-1,[-2,-3,1],108,Q(7,3),{-4:-1,5:1})
    ]
    bounds=list(map(Q,[".002",".003",".002",".021",".127",".013"]))
    tails=[]
    for (c,(a,b,k),h,g,lead),cap in zip(rows,bounds):
        check((abs(a)+abs(b)+abs(k))<=h and g<=4,'tail hypothesis')
        tail=4*12**3*x**8/(1-Q(1,100))
        for j in range(-11,12):
            if (j-c)%3: continue
            factor=Q(d(j)*(a+b*j+k*j**3),h)
            if factor==0:
                check(j not in lead,'missing term')
                continue
            q=e(j)-g
            check(q.denominator==1 and q>=0,'powers')
            if j in lead:
                check(q==0 and lead[j]==factor,'leading moment')
                continue
            check(q>0,'vanishing tail')
            tail+=abs(factor)*x**int(q)
        check(tail<cap,'moment')
        tails.append(tail)
    print('Six direct moment bounds:',[float(v) for v in tails])
    a,b,c,d,e,f=bounds
    loss=2*a+b*b/2+c*c+2*(d*d+e*e+f*f)
    coeff=Q('.964')-Q('.025')*Q('8.025')-loss
    check(coeff>Q(7,10)*Q('1.036'),'direct fermion')
    print('Primed lower',float(coeff),'pair-normalized lower',float(coeff/Q('1.036')))

if __name__=='__main__':
    small()
    wide()
    direct_fermion()
