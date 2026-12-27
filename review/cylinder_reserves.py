"""Exact independent audit of the two-field input to the wide appendix.

Python 3.9+, standard library. No imports from the supplied certificate.
Uses equations (T.1)-(T.11) with a different basis of intrinsic quartets.
"""
from math import factorial as fac, comb, prod
from fractions import Fraction as Q

if not __debug__:
    raise ValueError("Run without -O")
A = (2,4,5,6,7,8,9,10)
P = {0:{5:[-63,97,-123],6:[54,37,-84,-59],
        7:[287,12,-81,81,-181],8:[-78,67,-21,43,-110,142]},
     2:{3:[107,-92,-83],4:[-90,41,0,-79],
        5:[429,-117,-74,-122,-61],7:[-5,-38,-86,5,-32,-71,-48]}}
c = {0: Q(106,128), 2:Q(42,128)}
p = {(t,j,a):Q(e,128) for t in P for j,v in P[t].items() for a,e in zip(A,v)}

def C(n,k):
    return comb(n,k) if 0<=k<=n else 0

def product(*polys):
    result = [1]
    for poly in polys:
        new = [0]*(len(result)+len(poly)-1)
        for i,x in enumerate(result):
            for j,y in enumerate(poly):
                new[i+j] += x*y
        result = new
    return result

def K(M,t,j,a):
    return product(*([[1,-1]]*t+[[1,M]]*j))[a]

def angular():
    roots = [0,2,4,5,7,8,13,14,22,23]
    g = [-4*prod(Q(k-r,1-r) for r in roots) for k in range(11)]
    diffs = []
    while g:
        diffs.append(g[0])
        g = [y-x for x,y in zip(g,g[1:])]
    d0 = 1-sum(c[t]**2*Q(2**t,fac(t)) for t in c)-2-2*sum(diffs)
    assert d0 == Q(8292073,774918144)
    assert diffs[0]==0 and max(map(abs,diffs))<15
    slack, mass = [], []
    for a in A:
        raw = Q(4,3)*sum(v*Q(C(i,a)*2**a,3**i) for i,v in enumerate(diffs))
        S = X = Q(0)
        for (t,j,b),val in p.items():
            if b!=a:
                continue
            u2 = Q(C(t+j,t),C(t+j,a))*Q(2)**(t-a)*Q(K(2,t,j,a)**2,3**(t+j))
            S += Q(fac(t),2**t)*u2*val**2
            X += c[t]*val*u2
        delta = raw-Q(2,3)*(S+2*X)
        slack.append(delta*10**6//1)
        mass.append(-(-S*1000//1))
        assert delta>Q(2,3)*Q(8,10**5)*S
    assert slack == [36859,3714,58,160,364,114,178,9239]
    print('d0',d0, 'channel slacks rounded down in millionths',slack)
    print('sum of squares rounded up in thousandths',mass)

def basis(d):
    # Take F=(X+1)^m plus (X-2)^i, i=2,...,m. These independent
    # polynomials span the kernel of 3F'(2) - m F(2) for deg F<=m.
    eps = (d-5)%2
    m = (d-5-3*eps)//2
    for i in [0]+list(range(2,m+1)):
        factors = [[-2,1]]*(1+2*eps)+[[0,4,1]]*(2+i)+[[1,1]]*eps
        factors += [[1,1]]*(2*(m-i)) if i else [[2,0,1]]*m
        poly = product(*factors)
        assert len(poly)==d+1
        yield [x*2**a*fac(a)*fac(d-a) for a,x in enumerate(poly)]

def forms(d,Y):
    # Polarize the contact and the signed quartet separately.
    contact_vec = [sum(z*(C(d-1,a-1)-2*C(d-1,a)) for a,z in enumerate(y)) for y in Y]
    contact = [[Q(u*v,2*3**d*fac(d-1)) for v in contact_vec] for u in contact_vec]
    neg_R = [[Q() for _ in Y] for _ in Y]
    for t in P:
        def amps(j,k):
            return [sum(y[a]*p[t,j,a]*K(2,t,j,a)*K(3,t+j-a,k,d-a)
                        for a in A if a<=d and (t,j,a) in p) for y in Y]
        for j in P[t]:
            for k in P[t]:
                v = t+j+k
                if v<d:
                    continue
                weight = Q(fac(v-d),3**d*4**v*fac(j)*fac(k))
                for i,x in enumerate(amps(j,k)):
                    for l,y in enumerate(amps(k,j)):
                        neg_R[i][l] += weight*x*y
    return contact,neg_R

def combine(R,C,b):
    return [[x+b*y for x,y in zip(row,col)] for row,col in zip(R,C)]

def determinant(M,check_psd=False):
    assert M==list(map(list,zip(*M)))
    value,rank = Q(1),0
    while M:
        diag = M[0][0]
        if check_psd:
            assert diag>=0
        if not diag:
            assert all(x==0 for x in M[0])
            M=[row[1:] for row in M[1:]]
        else:
            rank+=1
            M=[[x-u*v/diag for x,v in zip(row[1:],M[0][1:])]
               for row,u in zip(M[1:],M[0][1:])]
        value *= diag
    return value,rank

def quartet():
    floors = []
    for d in [5]+list(range(7,17)):
        Y = list(basis(d))
        contact,neg_R = forms(d,Y)
        beta={11:Q(15,1000),13:Q(9266,10000),15:1-Q(11911,65536)}.get(d,Q())
        _,rank=determinant(combine(neg_R,contact,beta),True)
        print('degree',d,'dimension',len(Y),'beta',beta,'PSD rank',rank)
        if d%2==0:
            assert all(not any(row) for row in contact)
        elif d<15:
            # The rank-one determinant identity recovers the optimal reserve.
            base,_ = determinant(combine(neg_R,contact,Q(1)),True)
            half,_ = determinant(combine(neg_R,contact,Q(1,2)))
            alpha = base/(2*(base-half))
            floors.append(alpha*10**4//1)
            if d==13:
                assert alpha == Q(15519460529594516111729265871305,211370164071128191101609471115264)
        else:
            assert rank==3
            assert determinant(combine(neg_R,contact,Q(1)),True)[1]==4
    assert floors == [11009,10942,10356,9850,734]
    print('optimal odd degree contact reserve, 5 through 13, floors in 1e-4',floors)

if __name__=='__main__':
    angular()
    quartet()
