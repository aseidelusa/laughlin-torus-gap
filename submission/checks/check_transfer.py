#!/usr/bin/env python3
"""Numerical cross-check of (4), (5), (9) in Fermion_Transfer.tex.

Run with Python 3.9+ and NumPy: python3 check_transfer.py
The two M=7,8 examples use four fermions so disjoint contacts contribute.
They are sheared (d/Y is signed), with eta=2*pi*(d/Y)/M. Occupied
orbitals are ordered increasingly. v is the real parity-normalized
cylinder V1 profile. The operator tested is K with normalized insertion
before folding, not the exact torus range projector. Twists are gauged out.

For (4)-(5) compare full fixed-N torus matrices and the entire exchange
kernel, including complex tag phases. For (9) compare a normal-ordered
calculation on the ring to an explicit fermionic beam splitter into line
and environment modes, using a seeded complex state. The line Hamiltonian
can emit pairs *outside* the occupied support. Its second moment uses
those outputs as well. The transmission is a finite nontrivial test ramp
crossing the orbital seam, not the asymptotic scaling in the proof.

This is a floating-point diagnostic, not a bound on the infinite tail,
a check of the input cylinder gap, or a proof of the limiting argument.
The Gaussian window is shared by all calculations and normalized per
parity, so the identities hold even at the finite profile cutoff.
"""
from itertools import combinations
from math import pi, sqrt, ceil
import numpy as np


def bases(M):
    words = [list(combinations(range(M), n)) for n in range(5)]
    c = {}
    for n in range(1, 5):
        out = {w: i for i, w in enumerate(words[n-1])}
        c[n] = np.zeros((M, len(out), len(words[n])))
        for k, w in enumerate(words[n]):
            for p, j in enumerate(w):
                c[n][j, out[w[:p]+w[p+1:]], k] = (-1)**p
    return words, c


def pair_fields(W, c, n):
    # W[i,j,s] is the insertion in the ordered tensor (creation) convention.
    return np.einsum('ijs,jab,ibc->sac', W.conj(), c[n-1], c[n],
                     optimize=True) / sqrt(2)


def check(name, x, y):
    error = float(np.max(np.abs(x-y)))
    print('  %-41s %.3g' % (name, error))
    if not error < 2e-11:
        raise ArithmeticError(name)


def torus(M, eta, v, c):
    S = 2*M
    W = np.zeros((M, M, S), complex)
    for s in range(S):
        for r, coeff in v.items():
            if (r+s) % 2:
                continue
            i, j = (s+r)//2, (s-r)//2
            W[i % M, j % M, s] += coeff*np.exp(.5j*eta*(i*i+j*j))
    d2 = pair_fields(W, c, 2)[:, 0, :]
    d4 = pair_fields(W, c, 4)
    G = d2 @ d2.conj().T
    print('  max |G-I| = %.6g' % np.max(np.abs(G-np.eye(S))))
    f = d4.reshape(-1, d4.shape[-1])
    K = f.conj().T @ f
    repeated = f.conj().T @ (G @ d4.reshape(S,-1)).reshape(f.shape)
    disjoint = (d2 @ d4).reshape(-1, f.shape[1])
    D = disjoint.conj().T @ disjoint
    # Fold (5) using r=2i-s, r'=2i-t and the winding phase of f_t.
    J = np.zeros((S, M, S, M), complex)
    for s in range(S):
        for r, w in v.items():
            if (r+s) % 2:
                continue
            i, j = (s+r)//2, (s-r)//2
            for rp, wp in v.items():
                t, l = 2*i-rp, i-rp
                t0 = t % S
                phase = eta*((l*l-j*j)/2 - (t*t-t0*t0)/4)
                J[s, l % M, t0, j % M] += w*wp*np.exp(1j*phase)
    direct = np.einsum('ijs,ilt->sltj', W.conj(), W, optimize=True)
    check('(5) folded kernel vs direct swap', J, direct)
    # Columns of V correspond to all input four-electron basis vectors.
    V = np.einsum('lab,sbc->slac', c[2], d4, optimize=True)
    temp = (J.reshape(S*M, S*M) @ V.reshape(S*M,-1)).reshape(-1, f.shape[1])
    contraction = V.reshape(-1, f.shape[1]).conj().T @ temp
    check('(4) normal ordering vs direct K squared',
          repeated-2*contraction+D, K @ K)


def normal_moments(M, eta, v, c, psi, amp):
    # Substitute into already normal-ordered cylinder expressions.
    lo, hi = 2*min(amp), 2*max(amp)
    W = np.zeros((M, M, hi-lo+1), complex)
    for i in amp:
        for j in amp:
            W[i % M, j % M, i+j-lo] = (amp[i]*amp[j]).conjugate()*v.get(i-j, 0.)
    e2 = pair_fields(W, c, 2)[:, 0, :]
    y = pair_fields(W, c, 4) @ psi
    m1 = np.vdot(y, y)
    pairs = e2 @ y.T
    D = np.vdot(pairs, pairs)
    ay = {j: amp[j]*(c[2][j % M] @ y.T).T for j in amp}
    J = 0j
    # Here i is the contracted line orbital and has no transmission factor.
    for j in amp:
        for l in amp:
            for i in range(max(lo-j, lo-l), min(hi-j, hi-l)+1):
                J += (v.get(i-j, 0.) * v.get(i-l, 0.) *
                      np.vdot(ay[l][i+j-lo], ay[j][i+l-lo]))
    return m1, m1-2*J+D


def split_state(M, words, psi, amp):
    # Independent isometry on occupied ring modes, followed by exterior
    # multiplication. Line modes precede environment modes in the wedge.
    lifts = {i % M: i for i in amp}
    out = {}
    for w, coeff in zip(words[4], psi):
        for mask in range(16):
            z, factors = coeff, []
            for p, j in enumerate(w):
                i = lifts.get(j)
                a = amp.get(i, 0j)
                if mask & (1 << p):
                    if not a:
                        z = 0j
                        break
                    z *= a
                    factors.append((0, i))
                else:
                    z *= sqrt(max(0., 1-abs(a)**2))
                    factors.append((1, j))
            if z:
                swaps = sum(a > b for a, b in combinations(factors, 2))
                key = tuple(sorted(factors))
                out[key] = out.get(key, 0j) + (-1)**swaps*z
    check('beam-splitter state norm', sum(abs(z)**2 for z in out.values()), 1.)
    return out


def line_moments(state, v, amp):
    # Apply the actual line pair projector sum in the occupation basis.
    # Sorted pair i<j has annihilation coefficient sqrt(2)*v(i-j).
    result = {}
    for key, z in state.items():
        line = tuple(i for channel, i in key if channel == 0)
        env = key[len(line):]
        for a, b in combinations(range(len(line)), 2):
            i, j = line[a], line[b]
            rest = tuple(k for k in line if k != i and k != j)
            u = z * (-1)**(a+b-1) * 2*v.get(i-j, 0.)
            for r, w in v.items():
                if r >= 0 or (i+j+r) % 2:
                    continue
                l, m = (i+j+r)//2, (i+j-r)//2
                if l in rest or m in rest:
                    continue
                swaps = sum((k < l)+(k < m) for k in rest)
                dest = tuple((0, k) for k in sorted(rest+(l,m))) + env
                result[dest] = result.get(dest, 0j) + u*w*(-1)**swaps
    m1 = sum(z.conjugate()*result.get(k, 0j) for k, z in state.items())
    m2 = sum(abs(z)**2 for z in result.values())
    outside = sum(abs(z)**2 for k, z in result.items()
                  if any(i not in amp for channel, i in k if channel == 0))
    if outside < 1e-8:
        raise ArithmeticError('line edge test inactive')
    print('  line m1 = %.7f, m2 = %.7f, m2 outside cut = %.7f' %
          (m1.real, m2, outside))
    return m1, m2


def run(M, kappa, shear):
    cutoff = ceil(15/kappa)
    eta = 2*pi*shear/M
    r = np.arange(-cutoff, cutoff+1)
    weights = r*np.exp(-kappa**2*r**2/4)
    for p in (0, 1):
        sel = r % 2 == p
        weights[sel] /= np.linalg.norm(weights[sel])
    v = {int(j): float(z) for j, z in zip(r, weights) if j}
    print('M=%d N=4 kappa=%g d/Y=%g |r|<=%d' % (M, kappa, shear, cutoff))
    words, c = bases(M)
    torus(M, eta, v, c)
    rng = np.random.default_rng(20261227+M)
    psi = rng.normal(size=len(words[4])) + 1j*rng.normal(size=len(words[4]))
    psi /= np.linalg.norm(psi)
    amp = {i: min(.98, (p+1)*.46, (M-1-p)*.41)*np.exp(-.5j*eta*i*i)
           for p, i in enumerate(range(-2, M-3))}
    m1, m2 = normal_moments(M, eta, v, c, psi, amp)
    d1, d2 = line_moments(split_state(M, words, psi, amp), v, amp)
    check('(9) normal vs explicit first moment', m1, d1)
    check('(9) normal vs explicit second moment', m2, d2)


if __name__ == '__main__':
    run(7, .91, .41)
    run(8, .93, -.36)
    print('All diagnostic comparisons passed.')
