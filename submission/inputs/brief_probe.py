"""Untwisted rectangular torus. Diagnostic with finite Gaussian windows.
Compare an ordered-pair swap to a fold of the sampled cylinder kernel.
This checks a proposed identity for W, not the identification of W with the physical contact.
"""
import numpy as np
from math import pi, sqrt, ceil

def phi(k, x):
    g = np.exp(-x*x/2) / pi**0.25
    if k == 0:
        return g
    u, v = g, sqrt(2)*x*g
    for i in range(1,k):
        u,v = v, sqrt(2/(i+1))*x*v - sqrt(i/(i+1))*u
    return v

def probe(M, kappa, R):
    a, h = sqrt(2)*kappa, sqrt(1.5)*kappa
    def W(k):
        out = np.zeros((M,M,2*M))
        for s in range(2*M):
            q = ceil(R/a)
            i = s//2 + np.arange(-q,q+2)
            np.add.at(out[:,:,s],(i%M,(s-i)%M),
                      sqrt(a)*phi(k,kappa*(2*i-s)/sqrt(2)))
        return out

    W0 = W(0)
    gram = np.einsum('abs,abt->st', W0,W0)
    base = np.diag(gram)
    off = np.max(abs(gram - np.diag(base)))
    # A nontrivial symmetric tensor. Work with the full ordered tensors.
    z = np.random.default_rng(101+M).normal(size=(M,M,M))
    from itertools import permutations
    F = sum(z.transpose(p) for p in permutations(range(3)))
    F /= np.linalg.norm(F)
    f = np.einsum('abs,abc->sc', W0,F)
    moments, errors = [], []
    for k in [0,1,2,6]:
        w = W(k)
        swap = np.einsum('abs,act->sctb',w,w).reshape(2*M*M,2*M*M)
        fold = np.zeros_like(swap)
        for T in range(3*M):
            q = ceil(R/h)
            j = T//3 + np.arange(-q,q+2)
            r = h*(j-T/3)
            idx = (T-j)%(2*M)*M + j%M
            X, Y = np.meshgrid(r,r,indexing='ij')
            val = a*phi(k,-(X+2*Y)/sqrt(3))*phi(k,-(2*X+Y)/sqrt(3))
            np.add.at(fold,(idx[:,None],idx[None,:]),val)
            if k == 0:
                moments.append(abs(sqrt(h)*phi(1,r) @ f.ravel()[idx]))
        errors.append(np.max(abs(swap-fold)))
    return max(errors),max(moments),off

for R in (14,20):
    for M,kappa in ((4,0.8),(5,0.65),(6,1.1),(7,1.5),(9,0.85),(12,0.55)):
        err,mom,off = probe(M,kappa,R)
        print(f"R={R} M={M:2d} kappa={kappa:.2f} swap={err:.3g} moment={mom:.3g} offdiag={off:.3g}")
