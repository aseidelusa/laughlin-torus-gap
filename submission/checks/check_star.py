#!/usr/bin/env python3
"""Optional NumPy spot checks for section 2 of Fermion_Transfer.tex.

Direct Gaussian and angular quadrature for the continuous star and frames.
Test T and its CAR identity also by polarization on arbitrary complex tags
in the full 6-mode Fock space. This is floating-point evidence only. It
does not certify the uniform norm bound, the cylinder gap or the transfer.
"""
import numpy as np

M, dim = 6, 64
S = np.arange(-5, 7)                   # support of the auxiliary tags
J = np.arange(-2, 4)                   # injective mod M, crosses the seam
I = np.arange(S.min()-J.max(), S.max()-J.min()+1)
t = np.array([0., .23, .91, 1., .48, .65])
rng = np.random.default_rng(73193)

def annihilator(j):
    c = np.zeros((dim,dim))
    bit = 1 << int(j % M)
    for n in range(dim):
        if n & bit:
            c[n ^ bit,n] = (-1)**bin(n & (bit-1)).count("1")
    return c

def tag():
    y = rng.normal(size=(len(S),dim,2))
    return (y[:,:,0]+1j*y[:,:,1])/np.linalg.norm(y)

def quadrature(k):
    # Integrate the separated z and theta factors, without putting a
    # momentum delta or a pre-integrated Gaussian into the integrand.
    dz = .1
    z = np.arange(-10-9*k,10+9*k,dz)[:,None]
    theta = (2*np.pi/73)*np.arange(73)[:,None]
    phase = lambda n: np.exp(1j*theta*n)
    phi = lambda u: np.exp(-u*u/2)/np.pi**.25
    g0 = np.sqrt(k)*phi(k*J-z)
    g1 = np.sqrt(2*k)*(k*I-z)*phi(k*I-z)
    m = 2**.25*phi(k*S/np.sqrt(2)-np.sqrt(2)*z)
    def gram(g,n):
        u = phase(n)
        return dz*(g.T@g)*(u.conj().T@u)/len(theta)
    frame = max(np.max(abs(gram(m,S)-np.eye(len(S)))),
                np.max(abs(gram(g1,I)-k*np.eye(len(I)))))
    triple = lambda a,b,c: np.einsum('ui,uj,us->ijs',a,b,c.conj())
    return dz*triple(g1,g0,m)*triple(phase(I),phase(J),phase(S))/len(theta), frame

def probe(k,eta):
    a = np.array([t[q]*np.exp(-.5j*eta*j*j)*annihilator(j) for q,j in enumerate(J)])
    w = lambda r: (2/np.pi)**.25*k**1.5*r*np.exp(-(k*r)**2/4)
    r = np.arange(-128,129)
    L = np.array([np.sum(w(r[r%2==p])**2) for p in range(2)])
    v = lambda r: w(r)/np.sqrt(L[r%2])
    i,j,s = np.ix_(I,J,S)
    delta = (i+j==s)
    star,frame = quadrature(k)
    integral_err = np.max(abs(star-np.sqrt(k)/2*delta*w(i-j)))
    def T(y,coef):
        created = np.einsum('jba,sb->jsa',a.conj(),y)
        return np.einsum('ijs,jsa->ia',coef,created)
    x,y = tag(),tag()
    coeff = delta*v(i-j)
    Ty = T(y,coeff)
    synth_err = np.linalg.norm(Ty-T(y,2*star/np.sqrt(k*L[S%2])))
    # Independently sum the contraction over (i,s,t') with j=s-i, l=t'-i.
    # Include x != y so a transposed or conjugated inner product is visible.
    def error(x):
        ax,ay = (np.einsum('jab,sb->jsa',a,u) for u in (x,y))
        D, exchange = 0j,0j
        for h in I:
            live = [(q,int(u-h-J[0]),v(2*h-u)) for q,u in enumerate(S) if u-h in J]
            for q,jj,wq in live:
                D += wq*wq*t[jj]**2*np.vdot(x[q],y[q])
                for p,ll,wp in live:
                    exchange += wq*wp*np.vdot(ax[ll,q],ay[jj,p])
        return abs(np.vdot(T(x,coeff),Ty)-D+exchange)
    errs = [frame,integral_err,synth_err,error(y),error(x)]
    print(f'kappa={k:.2f} eta={eta:+.2f}  '+'  '.join(f'{e:.2e}' for e in errs))
    if not np.all(np.array(errs)<2e-12):
        raise ArithmeticError("star diagnostic failed")

if __name__ == '__main__':
    print('Absolute discrepancies: frames, star, synthesis, CAR, polarized CAR')
    for k,eta in [(.17,.39),(.64,-.44),(1.,0.),(1.55,.31)]:
        probe(k,eta)
