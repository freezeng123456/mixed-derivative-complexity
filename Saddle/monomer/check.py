"""Independent checks of the integral transfer and compressed masses.
Run in a scratch directory with python-flint 0.9.0. Writes monomer.jsonl.
"""
from math import factorial as fac, comb
from fractions import Fraction as F
from itertools import combinations_with_replacement
from functools import lru_cache
from flint import arb,ctx
import json
ctx.prec=500
out=[]
def markers(d):
    for k in range(3):
        for ij in combinations_with_replacement(range(d),k):
            yield tuple(ij.count(i) for i in range(d))
def fl(q):return arb(q.numerator)/q.denominator
def save(name,b,t,p,alt=None):
    if t is None:
        assert p is None
        out.append(dict(name=name,b=b,zero=True))
        return
    assert max(t.rad(),p.rad())<arb((1,-110))
    gap=(p-t).expm1()
    out.append(dict(name=name,b=b,zero=False,ref=t.str(80,more=True),proxy=p.str(80,more=True),gap=gap.str(16,more=True),
                    error=float(abs(gap).upper()),omit=float((alt-t).expm1()) if alt is not None else None))
def integral(name,N,Q):
    # Raw mixed derivative computed from the first nonzero order by product rule.
    d=len(N);n=sum(N);D=3*n
    a=[1-sum(q*k for q,k in zip(row,N)) for row in Q]
    assert min(a)>=0 and all(row[j]==Q[j][i] and row[j]>=0 for i,row in enumerate(Q) for j in range(d))
    @lru_cache(None)
    def exact(ns):
        if sum(ns)==0:return F(1)
        i=next(j for j,k in enumerate(ns) if k)
        m=list(ns);m[i]-=1
        v=a[i]*exact(tuple(m))
        for j,k in enumerate(m):
            if k:
                m[j]-=1;v+=k*Q[i][j]*exact(tuple(m));m[j]+=1
        return v
    # Independently pair a dummy before every original, using number of exchangeable partners.
    @lru_cache(None)
    def pair(ns,m):
        if m==0:
            # No monomers allowed when no dummies remain.
            if sum(ns)==0:return (F(1),)
            i=next(j for j,k in enumerate(ns) if k)
            M=list(ns);M[i]-=1
            x=F(0)
            for j,k in enumerate(M):
                if k:
                    M[j]-=1;x+=k*Q[i][j]*pair(tuple(M),0)[0];M[j]+=1
            return (x,)
        p=[F(0)]*(1+m//2)
        if m>=2:
            for r,t in enumerate(pair(ns,m-2)):
                p[r+1]+=F(2*(m-1),D*D)*t
        for j,k in enumerate(ns):
            if k and a[j]:
                M=list(ns);M[j]-=1
                for r,t in enumerate(pair(tuple(M),m-1)):
                    p[r]+=k*a[j]/D*t
        return tuple(p)
    # A rational mesh. Integrate each basis function once, certifying weights by ball arithmetic.
    steps=64;U=2*(D+10);q=(1-arb(1)/(steps*U))**U
    mom=[arb(0) for _ in range(1+D//2)]
    w=1
    for j in range(1,U*steps+1):
        w*=q;u=w/steps
        for r in range(len(mom)):
            mom[r]+=u;u*=arb(j)/steps
    for b in markers(d):
        ns=tuple(k-v for k,v in zip(N,b));m=D-sum(b)%2
        if min(ns)<0:
            save(name,b,None,None);continue
        ff=1
        for k,v in zip(N,ns):ff*=fac(k)//fac(v)
        truth=exact(ns)*ff
        coeff=pair(ns,m)
        assert ff*F(D**m,fac(m))*sum(fac(r)*t for r,t in enumerate(coeff))==truth
        proxy=ff*fl(F(D**m,fac(m)))*sum(mom[r]*fl(t) for r,t in enumerate(coeff))
        if not truth:
            assert proxy.is_zero()
            save(name,b,None,None)
        else:
            assert abs(proxy/fl(truth)-1)<Fltol
            save(name,b,fl(truth).log(),proxy.log())
def lp(m,k):
    m=arb(m)
    return -m+k*m.log()-arb(k+1).lgamma()
def pref(N,b,ell):
    return ell+sum(arb(k+1).lgamma()+(s-k)*arb(k).log() for k,s in zip(N,b))
def pinned(H):
    L=2**130
    N=[L+2*H,L,2*H]
    for b in markers(3):
        i,j,k=b;M=2*H-k;target=2*H-i+j
        p=arb(0)
        for z in range(min(M,target)+1):
            p+=arb(comb(M,z))*lp(H,target-z).exp()
        p*=arb((1,-M))
        base=pref(N,b,L+3*H)+lp(2*H,M)
        truth=base+lp(L,L-j)+p.log()
        estimate=base-(6*H*L*arb.pi()**2).log()/2
        omission=base-(4*H*L*arb.pi()**2).log()/2
        save("erased-"+str(H),b,truth,estimate,omission)
def raremass(n,k,delta):
    t=(n-k)%2
    if delta==0 and t:return None
    value=(lp(delta,t) if not delta.is_zero() else 0)+lp((arb(n)-delta)/2,(n-k-t)//2)
    if not delta.is_zero():
        # Consecutive feasible counts are two apart. The ratio is
        # delta² (n-k-t)/((n-delta)(t+1)(t+2)) <= delta².
        value+=arb(0,2*delta**2)
    return value
def rare(e):
    n=2**225+1;R=2**109+1
    t=arb((1,-e)) if e else arb(0)
    for b in markers(1):
        x=raremass(n,b[0],t);y=raremass(R,b[0],t)
        if x is not None:
            f=pref([n],b,(arb(n)+t)/2)
            x+=f;y+=f+((arb(R)-t)/(arb(n)-t)).log()/2
        save("singleton-"+str(e),b,x,y)
def all_erased():
    N=[2**140,2**170+1,2**213+2]
    for b in markers(3):
        # a=1, Q=0. Exact derivative is the product of falling factorials.
        x=arb(0)+sum(arb(k-i).log() for k,j in zip(N,b) for i in range(j))
        y=pref(N,b,sum(N))-sum((2*arb.pi()*k).log()/2 for k in N)
        save("empty",b,x,y)
if __name__=="__main__":
    Fltol=arb(1)/32
    integral("mixed",[3,2,1],[[F(1,6),F(1,8),F(1,4)],[F(1,8),F(1,5),0],[F(1,4),0,0]])
    for s in [F(1,2**340),F(0)]:
        integral("odd-"+str(bool(s)),[3,2],[[F(1-s,3),0],[0,F(1,2)]])
    integral("all-singletons",[2,2],[[F(0)]*2]*2)
    pinned(512);rare(8192);rare(0);all_erased()
    with open('monomer.jsonl','w') as f:
        for row in out:print(json.dumps(row),file=f)
    for name in dict.fromkeys(x['name'] for x in out):
        g=[x for x in out if x['name']==name]
        print(name,len(g),"zeros",sum(x['zero'] for x in g),"max relative error",max(x.get('error',0) for x in g),"omit",g[0].get('omit'))

