"""Verify the listed polynomial identities by integer arithmetic alone."""
from collections import defaultdict
from math import comb
cases = [
    ({i+3:w for i,w in enumerate([44,205,240,110,20,6])}, 25,24,16,1,
     [1089,4356,9355,10390,5305,1236,144]),
    ({3:572,13:297,33:13}, 243,143,18404100,10,[16,4,1])
]
for p,A,B,c,s,q in cases:
    delta=defaultdict(int)
    for i,u in p.items():
        for j,v in p.items():
            delta[i+j]+=u*v*(A*i*j-B*i*i)
    for k in range(5):
        for j,v in enumerate(q):
            delta[6+s*(k+j)]-=c*comb(4,k)*(-1)**k*v
    assert not any(delta.values())
    print('Verified', p)
