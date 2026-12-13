"""Deterministic special-case checks of BinaryGraph.md. Use python-flint 0.9.0.
All model comparisons use natural logs of unnormalized raw derivatives.
Numerical observation of a gap is distinct from certifying asymptotic constants.
"""
from itertools import combinations_with_replacement
from flint import arb,ctx
from math import comb
import json
ctx.prec=516

def lp(mu,k):
    assert k>=0 and mu>0
    mu=arb(mu)
    return -mu+mu.log()*k-arb(k+1).lgamma()
def marks(d):
    yield (0,)*d
    for ij in combinations_with_replacement(range(d),2):yield tuple(ij.count(i) for i in range(d))
def pref(N,b):
    return sum(arb(n+1).lgamma()+arb(n)/2+(v-n)*arb(n).log() for n,v in zip(N,b))
def report(rows,name,b,T,U,alt=None):
    if T is None:
        assert U is None
        rows.append(dict(name=name,marker=b,zero=True))
        return
    assert T.is_finite() and U.is_finite()
    assert max(T.rad(),U.rad())<arb((1,-140))
    rel=(U-T).expm1()
    a=dict(name=name,marker=b,zero=False,log_ref=T.str(95,more=True),log_proxy=U.str(95,more=True),
           rel=rel.str(12,more=True),rel_ub=float(abs(rel).upper()))
    if alt is not None:a['omitted']=float((alt-T).expm1())
    rows.append(a)
def covariance(rows,H):
    L=2**120;M=4*H
    N=[L+2*H+M//2,L+M//2,M]
    R=2**96
    for b in marks(3):
        p,q,r=b;S=M-r
        # Conditional allocation z of the S satellite slots to the first core vertex.
        # Base at the lowest z with nonnegative h, and update by exact rational odds.
        z0=max(0,H+M//2+(-p+q-r)//2-(H+M))
        k=L+z0-M//2-q+r;h=H+M//2+(-p+q-r)//2-z0
        assert 2*h+k+z0==N[0]-p and k+S-z0==N[1]-q
        term=(arb(comb(S,z0))*2**(-arb(S)))*(lp(L,k)+lp(H,h)).exp()
        mass=term
        for z in range(z0,min(S,z0+h)):
            term*=arb((S-z)*L*h)/((z+1)*(k+1)*H)
            mass+=term;k+=1;h-=1
        base=pref(N,b)+lp(M,S)
        truth=base+mass.log()
        # Smaller population L' with one parity type. It shares the same default means.
        bg=lp(R//2,(R-p-q+r)//2)+(arb.pi()*R).log()/2
        proxy=base+bg-arb.pi().log()-arb(4*H*L+M*(L+H)).log()/2
        nocov=base+bg-arb.pi().log()-arb(4*H*L).log()/2
        report(rows,'satellite-%s'%H,b,truth,proxy,nocov)
def raremass(N,b,r):
    k=(N[0]-b[0])%2
    assert k==(N[1]-b[1])%2
    if k and r==0:return None
    z=lp(r,k) if r>0 else arb(0)
    for n,h in zip(N,b):
        z+=lp((arb(n)-r)/2,(n-h-k)//2)
    if r>0:
        # Ratio of successive terms ≤ 2r² uniformly, so log tail ≤ 4r².
        z+=arb(0,4*r*r)
    return z
def rare(rows,eps):
    n=2**256+1; R=2**115+1
    N=[n,n]; V=[R,R]
    r=arb((1,-eps)) if eps else arb(0)
    for b in marks(2):
        x=raremass(N,b,r);y=raremass(V,b,r)
        if x is not None:
            x+=pref(N,b)
            y+=pref(N,b)+((arb(R)-r)/(arb(n)-r)).log()
        report(rows,'rare-%s'%eps,b,x,y)
def bip(rows,profile):
    L=2**160
    a,b=profile; M=a+b
    N=[L+a,L+b,M]
    R=2**96
    for h in marks(3):
        p,q,r=h
        k=L+(r-p-q)//2
        assert 2*k==N[0]-p+N[1]-q-(M-r)
        x=N[0]-p-k;y=N[1]-q-k
        if min(x,y)<0 or (x and not a) or (y and not b):
            truth=proxy=None
        else:
            base=pref(N,h)+(lp(a,x) if a else 0)+(lp(b,y) if b else 0)
            truth=base+lp(L,k)
            proxy=base+lp(R,k-L+R)+(arb(R)/L).log()/2
        report(rows,'bip-%s-%s'%profile,h,truth,proxy)

def weak_join():
    # Two odd blocks, balanced including diagonals. One tiny bridge. The cut-off
    # labels use exact integer matching sums after clearing the common denominator.
    from functools import lru_cache
    from math import prod
    for m in (3,5,7):
        d=2*m;Z=2**500;Q=[[Z*int(i//m==j//m) for j in range(d)] for i in range(d)]
        Q[0][0]-=1;Q[m][m]-=1;Q[0][m]=Q[m][0]=1
        assert all(sum(row)==m*Z for row in Q)
        @lru_cache(None)
        def hf(labels):
            if not labels:return 1
            return sum(Q[labels[0]][j]*hf(labels[1:k]+labels[k+1:]) for k,j in enumerate(labels) if k and Q[labels[0]][j])
        count=hf(tuple(range(d)))
        assert count==Z**(m-1)*prod(range(1,m,2))**2
        # Remove the bridge. Both odd blocks have no complete pairing.
        Q[0][m]=Q[m][0]=0;hf.cache_clear()
        assert hf(tuple(range(d)))==0
        assert hf(tuple(i for i in range(d) if i not in (0,m)))==count
        print('odd blocks',m,'exact count and forced bridge OK')
if __name__=='__main__':
    rows=[]
    for h in (32,128,512):covariance(rows,h)
    rare(rows,10000);rare(rows,0)
    bip(rows,(3,2));bip(rows,(1,0))
    weak_join()
    for name in dict.fromkeys(x['name'] for x in rows):
        group=[x for x in rows if x['name']==name]
        print(name,'entries',len(group),'zeros',sum(x['zero'] for x in group),
              'max relative error upper',max(x.get('rel_ub',0) for x in group),
              'value error ignoring satellite covariance',group[0].get('omitted'))
    with open('binary_logs.jsonl','w') as f:
        for row in rows:print(json.dumps(row),file=f)
