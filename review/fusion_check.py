"""Independent physical-fusion check. Run with Python 3.9+ and NumPy.
Finite quadrature and cutoffs are diagnostics only, never used for a bound.
"""
from itertools import combinations
from math import pi, sqrt, comb
import numpy as np


def check(M, shear, alpha, chi):
    kappa = sqrt(2*pi/M)*(1-shear**2)**.25
    Y, L, d = 2*pi/kappa, M*kappa, shear*2*pi/kappa
    eta = kappa*d/M
    # Rectangular fundamental region of the sheared lattice.
    x, weights = np.polynomial.legendre.leggauss(88)
    x = L*(1+x[:, None])/2
    y = np.arange(80)[None, :]*Y/80
    sqrtw = np.sqrt(weights[:, None]*L*Y/(2*80))
    def mode(a, j, x=x, y=y):
        q = j+a*alpha+a*M*np.arange(-5, 6)[:, None, None]
        phase = chi*q/M-kappa*d*(q*q/(2*a*M)+q/2)+kappa*q*y
        X = x-kappa*q/a
        mode = np.sqrt(np.sqrt(a)/(Y*np.sqrt(pi)))*np.exp(-a*X*X/2+1j*phase)
        return np.array([mode.sum(axis=0),(-a*X*mode).sum(axis=0),(1j*kappa*q*mode).sum(axis=0)])
    orth = boundary = 0.
    for a in (1, 2):
        modes = np.stack([mode(a,j) for j in range(a*M)],axis=-1)
        V = (modes[0]*sqrtw[:,:,None]).reshape(-1,a*M)
        orth = max(orth, abs(V.conj().T@V-np.eye(a*M)).max())
        for j in range(a*M):
            boundary=max(boundary,abs(mode(a,j,x+L,y+d)[0]-np.exp(1j*a*(chi+L*y))*modes[0,:,:,j]).max(),
                         abs(mode(a,j,x,y+Y)[0]-np.exp(2j*pi*a*alpha)*modes[0,:,:,j]).max())
        if a==1:
            u,ux,uy = modes
    pairs = list(combinations(range(M),2))
    def wedge_grad(der):
        return np.stack([((der[:,:,i]*u[:,:,j]-u[:,:,i]*der[:,:,j])*sqrtw/sqrt(2)).ravel()
                         for i,j in pairs],axis=1)
    dx,dy = wedge_grad(ux),wedge_grad(uy)
    H = 8*pi*(dx.conj().T@dx+dy.conj().T@dy)
    A = sqrt(16*pi)*(V.conj().T@dx)
    # Independently form the two labeled matrices of the transfer.
    B = np.zeros_like(A)
    prices = np.zeros(2*M)
    for s in range(2*M):
        for r in range(-80+s%2,81,2):
            w = (2/pi)**.25*kappa**1.5*r*np.exp(-(kappa*r)**2/4)
            prices[s]+=w*w
            i,j=(s+r)//2,(s-r)//2
            ij=(i%M,j%M)
            if ij in pairs:
                B[s,pairs.index(ij)]+=sqrt(2)*w*np.exp(-.5j*eta*(i*i+j*j))
    Herror = abs(H-B.conj().T@B).max()
    Aerror = abs(np.exp(-.25j*eta*np.arange(2*M)[:,None]**2)*A-B).max()
    K = B.conj().T@(B/prices[:,None])
    eig, unit = np.linalg.eigh(H)
    P = unit[:,eig>1.e-9] @ unit[:,eig>1.e-9].conj().T
    dist = abs(np.linalg.eigvalsh(K-P)).max()
    assert max(boundary,orth,Herror,Aerror)<1.e-10
    nullities=[]
    for n in range(2,min(4,M)+1):
        words = list(combinations(range(M),n))
        tails = list(combinations(range(M),n-2))
        amp = np.zeros((2*M,len(tails),len(words)),dtype=complex)
        for col,word in enumerate(words):
            for p,q in combinations(range(n),2):
                tail=word[:p]+word[p+1:q]+word[q+1:]
                amp[:,tails.index(tail),col] = (-1)**(p+q-1)*A[:,pairs.index((word[p],word[q]))]
        amp = amp.reshape(-1,len(words))
        nullity = len(words)-np.linalg.matrix_rank(amp,tol=1.e-9)
        expected = (M*comb(M-2*n-1,n-1))//n if M>=3*n else 0
        assert nullity==expected
        nullities.append(nullity)
    print(f"{M:2d} {shear:+.2f}   {boundary:.2e}    {orth:.2e}   {Aerror:.2e}   {Herror:.2e}   {dist:.6f}   {nullities}")


if __name__ == '__main__':
    print(' M shear   boundary    orbitals   fusion     H          ||K-P||    nullities(N=2,3,4)')
    for M,shear in enumerate([.49,-.43,+.27,.49,-.43,.31,-.49,0.,.49],2):
        check(M,shear,.27,1.21)
