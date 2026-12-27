"""Independent finite checks with twisted orbitals, no package imports.
Python 3.9+, NumPy. All tolerances here are diagnostic only.
"""
from itertools import combinations
from math import pi, sqrt, comb
import numpy as np

def orbitals(M,k,shear,alpha,chi,nx=96,ny=100):
    # A rectangle is also a fundamental domain when the seam is skewed.
    # Fix the phase of every base lift to 1, propagate boundary conditions.
    L,Y=M*k,2*pi/k
    d=shear*Y
    x=L*(np.arange(nx)+.5)/nx
    y=Y*(np.arange(ny)+.5)/ny
    def field(a,x,y):
        J=np.arange(-4*a*M,5*a*M)
        base=J%(a*M)
        q=J//(a*M)
        c=np.exp(1j*(a*q*chi-k*d*(q*(base+a*alpha)+a*M*q*(q+1)/2)))
        u=k*(J+a*alpha)
        gauss=np.exp(-a/2*(x[:,None]-u/a)**2)
        h=np.exp(1j*np.outer(y,u))*c*sqrt(sqrt(a)/(Y*sqrt(pi)))
        def fold(m):
            return np.einsum('ij,kj->ikj',gauss*m,h).reshape(len(x)*len(y),-1,M*a).sum(axis=1)
        return fold(1),fold(u-a*x[:,None]),fold(1j*u)
    f,fx,fy=field(1,x,y)
    g=field(2,x,y)[0]
    measure=Y*L/(nx*ny)
    grams=[measure*(u.conj().T@u) for u in (f,g)]
    err=max(abs(a-np.eye(len(a))).max() for a in grams)
    assert err<5e-13
    I,J=np.array(list(combinations(range(M),2))).T
    # Relative derivative at coincidence. Compute both directions explicitly.
    grads=[(v[:,I]*f[:,J]-f[:,I]*v[:,J])/sqrt(2) for v in (fx,fy)]
    direct=8*pi*measure*sum(h.conj().T@h for h in grads)
    D=4*sqrt(pi)*measure*(g.conj().T@grads[0])
    # Relate base lift phase conventions for both charges.
    def phase(a):
        j=np.arange(a*M)+a*alpha
        return np.exp(1j*chi*j/M-1j*k*d*(j*j/(2*a*M)+j/2))
    corr=phase(1)[I]*phase(1)[J]
    return D*corr[None,:]/phase(2)[:,None],direct*corr[None,:]*corr.conj()[:,None]

def folded(M,k,shear):
    eta=2*pi*shear/M
    index={pair:i for i,pair in enumerate(combinations(range(M),2))}
    D=np.zeros((2*M,len(index)),complex)
    L=np.zeros(2)
    for r in range(-60,61):
        w=(2/pi)**.25*k**1.5*r*np.exp(-(k*r)**2/4)
        L[r%2]+=w**2
        for s in range(r%2,2*M,2):
            i,j=(s+r)//2%M,(s-r)//2%M
            if i<j:
                D[s,index[i,j]]+=sqrt(2)*w*np.exp(-.25j*eta*r*r)
    return D,L[np.arange(2*M)%2]

def lift(M,N,U):
    # Embed an unordered pair matrix with the exterior removal signs.
    pairs=list(combinations(range(M),2))
    basis={word:i for i,word in enumerate(combinations(range(M),N))}
    H=np.zeros((len(basis),len(basis)),complex)
    for rest in combinations(range(M),N-2):
        block=[]
        for col,pair in enumerate(pairs):
            if set(pair).isdisjoint(rest):
                flips=sum(x>y for x in pair for y in rest)
                block.append((col,basis[tuple(sorted(pair+rest))],(-1)**flips))
        ii,jj,sign=np.array(block).T
        H[np.ix_(jj,jj)]+=np.outer(sign,sign)*U[np.ix_(ii,ii)]
    return H

def test(M,k,shear,a,chi):
    F,H=orbitals(M,k,shear,a,chi)
    D,L=folded(M,k,shear)
    e1=np.max(abs(D-F))
    e2=np.max(abs(D.conj().T@D-H))
    assert max(e1,e2)<3e-12
    U=D/np.sqrt(L[:,None])
    G=U@U.conj().T
    P=U.conj().T@np.linalg.solve(G,U)
    K=U.conj().T@U
    pd=np.linalg.eigvalsh(D@D.conj().T)[0]
    eps=max(abs(np.linalg.eigvalsh(G)-1))
    print(f'M={M}, k={k:.6f}, d/Y={shear:+.3f}, alpha={a}, chi={chi}')
    print(f'  contact max errors  field={e1:.3g}  matrix={e2:.3g}  norm(K_pair-P)={eps:.8g}  Lambda={pd:.8g}')
    for N in sorted({2,3,4,M//3,M}):
        if N<2: continue
        p=M-3*N
        rank0=M*comb(p+N-1,N-1)//N if p>=0 else 0
        A,B,C=(lift(M,N,Z) for Z in (K,P,H/pd))
        for T in (A-(1-eps)*B,(1+eps)*B-A,C-B):
            assert np.linalg.eigvalsh(T)[0]>-2e-10
        gaps=[]
        for T in (A,B,C):
            v=np.linalg.eigvalsh(T)
            assert (abs(v)<2e-10).sum()==rank0 and v[0]>-2e-10
            gaps.append(v[rank0])
        print(f'  N={N:2d} zeros={rank0:3d}  gaps K, Psum, H/Lambda   '+' '.join(f'{e:.8f}' for e in gaps))

if __name__=='__main__':
    for args in [(5,sqrt(sqrt(3)*pi/5),.5,.137,-.94),
                 (6,1.11,-.32,-.213,1.951),
                 (7,.91,.41,.357,1.79),
                 (8,.93,-.36,.48,-2.13),
                 (9,sqrt(2*pi/9),0,.229,2.17),
                 (9,1.68,.29,-.125,-1.4),
                 (12,sqrt(2*pi/12),0,0,0)]:
        test(*args)
    print('All independent finite diagnostics passed.')

