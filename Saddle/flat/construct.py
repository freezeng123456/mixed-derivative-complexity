"""Print a certified polynomial for order 2m and peak c. Only standard library."""
from fractions import Fraction as Q
from itertools import accumulate, count
from math import ceil, gcd, lcm
import sys

def solve(rows):
    # Gauss-Jordan elimination of a square augmented system.
    rows = [[Q(x) for x in row] for row in rows]
    for j in range(len(rows)):
        k = next(i for i in range(j, len(rows)) if rows[i][j])
        rows[j], rows[k] = rows[k], rows[j]
        pivot = rows[j][j]
        rows[j] = [x/pivot for x in rows[j]]
        for i,row in enumerate(rows):
            if i != j:
                rows[i] = [x-row[j]*y for x,y in zip(row,rows[j])]
    return [row[-1] for row in rows]

def floors(poly, N):
    # Find each simple positive root's grid cell. Their sum bounds the largest.
    # A missed sign change can only reject the grid, never admit a bad result.
    deg = len(poly)-1
    coeff = [c*N**j for j,c in enumerate(reversed(poly))]
    scale = lcm(*(c.denominator for c in coeff))
    coeff = [int(c*scale) for c in coeff]
    prev, roots = coeff[-1], []
    for k in range(1, ceil(-N*poly[-2])+1):
        val=0
        for c in coeff:
            val=val*k+c
        if val == 0:
            roots.append(k)
        elif prev*val < 0:
            roots.append(k-1)
        prev=val
        if len(roots) == deg:
            return roots
    return []

def certify(P,m,c):
    p = 2*m
    lo, hi = 2*min(P), 2*max(P)
    if lo <= 0 or hi-lo < p or min(P.values())<=0:
        return False
    if gcd(*(k-min(P) for k in P))!=1:
        return False
    A,B=c.numerator+c.denominator,c.denominator
    h=[0]*(hi-lo+1)
    for i,u in P.items():
        for j,v in P.items():
            h[i+j-lo]+=u*v*(A*i*j-B*i*i)
    for _ in range(p):
        h=list(accumulate(h))
        if h.pop()!=0:
            return False
    return min(h)>0

def construct(m,c):
    c=Q(c)
    if m<1 or c<=0:
        raise ValueError('Need positive m and c')
    n=m+1
    M=[Q(1)]
    for j in range(2*n-1):
        M.append((1/c+j)*M[-1])
    poly=solve([M[j:j+n]+[-M[n+j]] for j in range(n)])+[Q(1)]
    for power in count():
        N=2**power
        cells=floors(poly,N)
        if not cells:
            continue
        nodes=[k for i,b in enumerate(cells) for k in (b-1,b+(2 if i==0 else 3))]
        if min(nodes)<1 or len(set(nodes))<len(nodes):
            continue
        weights=solve([[k**j for k in nodes]+[v*N**j] for j,v in enumerate(M)])
        if min(weights)<=0:
            continue
        scale=lcm(*(w.denominator for w in weights))
        P={k:int(scale*w) for k,w in zip(nodes,weights)}
        if certify(P,m,c):
            return N, P

if __name__ == '__main__':
    m,c=int(sys.argv[1]),Q(sys.argv[2])
    N,P=construct(m,c)
    print(f'order={2*m}, peak={c}, grid={N}, coefficients={P}')
