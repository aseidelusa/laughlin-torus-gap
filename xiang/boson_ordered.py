"""Small-flux check in ordered tensor coordinates, independent of repository code."""
from collections import Counter, defaultdict
from itertools import product
from math import comb
import sys

def compile_blocks(m, n):
    # One basis vector is the sum of all distinct ordered tensors with given word.
    blocks = [(Counter(), defaultdict(list)) for _ in range(m)]
    for word in product(range(m), repeat=n):
        w = tuple(sorted(word))
        if all((w[(i+1)%n]-w[i])%m>=2 for i in range(n)):
            continue
        metric, rows = blocks[sum(w)%m]
        metric[w] += 1
        # Fix the first lift in [0,m-1] and shift the second by the winding.
        i,j,*v = word
        for winding in range(-2,3): # |winding|>=3 implies |r|>=2m+1>=9
            l=j+m*winding
            r=i-l
            if abs(r)<=5:
                rows[((i+l)%(2*m),tuple(v))].append((w,r*r//4))
    for metric, rows in blocks:
        index = {w:k for k,w in enumerate(metric)}
        entries = [(comb(n,2)*(2-s%2), [(index[w],p) for w,p in entries])
                   for (s,v),entries in rows.items()]
        yield list(metric.values()), entries

def gmat(metric,entries,x,y):
    # 2*20^12 times Gram, with input metric subtracted later.
    powers=[(1,0)]
    for j in range(6):
        r,i=powers[-1]
        powers.append((x*r-y*i,y*r+x*i))
    powers=[(r*20**(6-p),i*20**(6-p)) for p,(r,i) in enumerate(powers)]
    d=len(metric)
    A=[[0]*d for _ in metric]
    B=[[0]*d for _ in metric]
    for weight,e in entries:
        for j,p in e:
            a,b=powers[p]
            for k,q in e:
                c,f=powers[q]
                A[j][k]+=weight*(a*c+b*f)
                B[j][k]+=weight*(a*f-b*c)
    assert all(A[j][k]==A[k][j] and B[j][k]==-B[k][j] for j,k in product(range(d),repeat=2))
    return A,B

def check(A,B,D,num,den):
    for j,d in enumerate(D):
        r,x=divmod(2*20**12*d*num,den)
        assert x==0
        A[j][j]-=r
    # Hermitian elimination, pivot at the last coordinate, upper triangle.
    div=1
    for k in reversed(range(len(A))):
        p=A[k][k]
        if B[k][k]!=0 or p<=0:
            return False
        for i in range(k):
            a,b=A[i][k],B[i][k]
            for j in range(i,k):
                c,d=A[j][k],B[j][k]
                A[i][j],r=divmod(p*A[i][j]-a*c-b*d,div)
                B[i][j],q=divmod(p*B[i][j]-b*c+a*d,div)
                assert not(r or q)
        div=p
    return True

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Enable assertions")
    diagnostic='--sample' in sys.argv
    if diagnostic:
        import numpy as np
    num=int(sys.argv[1]) if len(sys.argv)>1 and sys.argv[1].isdigit() else 49
    for m in range(4,8):
        for n in range(3,m//2+2):
            worst=(1e20,)
            cnt=0
            for t,(D,entries) in enumerate(compile_blocks(m,n)):
                for x,y in product(range(10),range(5)):
                    A,B=gmat(D,entries,x,y)
                    if diagnostic:
                        q=(np.asarray(A)+1j*np.asarray(B))/(2*20**12*np.sqrt(np.outer(D,D)))
                        worst=min(worst,(np.linalg.eigvalsh(q)[0],x,y,t))
                    else:
                        if not check(A,B,D,num,100): raise ValueError((m,n,t,x,y))
                    cnt+=1
            assert cnt==50*m
            print(m,n,cnt,worst if diagnostic else f'passed at {num}/100',flush=True)
