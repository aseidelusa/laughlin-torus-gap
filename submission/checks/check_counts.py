#!/usr/bin/env python3
"""Exact small counts for Kernel_Count. No magnetic Hamiltonian is diagonalized."""
from math import comb
from itertools import combinations

def cyclic(M, N, b):
    # Enumerate configurations directly using labeled sites.
    return sum(all(y-x >= b for x,y in zip(w,w[1:]+(w[0]+M,)))
               for w in combinations(range(M),N))

def invariants(M, N, b, p):
    # Enumerate the finite group by columns of A^{-1} modulo Z^N.
    # In units 1/(p M) the inverse matrix is M I - b 11^T.
    zero=(0,)*N
    todo=[zero]
    seen={zero}
    while todo:
        x=todo.pop()
        for i in range(N):
            y=tuple((a-b+M*(i==j)) % (p*M) for j,a in enumerate(x))
            if y not in seen:
                seen.add(y)
                todo.append(y)
    if len(seen)!=M*p**(N-1):
        raise ArithmeticError(('determinant',M,N,b,p))
    return len({tuple(sorted(w)) for w in seen})

if __name__=='__main__':
    counts=orbits=0
    for b in (2,3):
        for N in range(2,7):
            for p in range(-3,5):
                M=b*N+p
                d=0
                if p>=0:
                    d,rem=divmod(M*comb(p+N-1,N-1),N)
                    if rem:
                        raise ArithmeticError(('integrality',M,N,b))
                if d!=cyclic(M,N,b):
                    raise ArithmeticError(('cyclic',M,N,b))
                counts+=1
                if p>0:
                    if d!=invariants(M,N,b,p):
                        raise ArithmeticError(('invariants',M,N,b))
                    orbits+=1
    print(counts,'cyclic counts and',orbits,'positive-flux-excess orbit counts passed.')
    print('These finite counts do not establish the holomorphic identification.')
