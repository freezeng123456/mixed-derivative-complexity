"""Noisy log-value point queries, with test-only rank-one coefficients.
Use python-flint 0.9.0 from a scratch directory. Writes side.jsonl.
"""
from flint import arb,ctx
from functools import lru_cache
import json
ctx.prec=384
def side_sum(lo,hi,oracle,m=512):
    # Returns log of the estimated sum. The oracle returns a downward
    # log approximation within log(1+1/m) of truth on the known interval.
    u=lru_cache(None)(oracle)
    sampled=[]
    a,b=lo,hi
    while b-a>=3:
        t=(b-a)//3;x=a+t;y=b-t
        sampled.extend([x,y])
        if u(x).mid()<=u(y).mid():a=x+1
        else:b=y-1
    sampled.extend(range(a,b+1))
    p=max(sampled,key=lambda i:u(i).mid())
    M=u(p);half=M-arb(2).log()
    total=arb(1)
    sides=[]
    for sign,length in [(1,hi-p),(-1,p-lo)]:
        if length<=0:continue
        a,b=0,length+1
        while b-a>1:
            i=(a+b)//2
            if u(p+sign*i).mid()>=half.mid():a=i
            else:b=i
        d=b
        sides.append([sign,length,d])
        for j in range(4*m.bit_length()):
            start=j*d;end=min(start+d,length)
            if start>=end:break
            width=max(1,d*3**j//(m*2**j))
            while start<end:
                z=min(start+width,end)
                logw=u(p+sign*z)-M
                if logw.mid()>=0:total+=z-start
                elif logw.mid()>-5000:total+=(z-start)*logw.exp()
                else:total+=arb(0,(1,-7000))*(z-start)
                start=z
    return M+total.log(),u.cache_info().misses,p,sides
def lg(k):
    assert k>=0
    return arb(k+1).lgamma()
def noise(index,mode,step):
    # Choose opposite extremes on adjacent even and odd integers, all
    # downward, or adversarial high/low patches independent of the mode.
    if mode=="parity":q=1 if index%2 else 99
    elif mode=="blocks":q=1+((index*0x9e3779b97f4a7c15)%(2**64))*98//(2**64)
    else:q=99
    return step*q/100
def experiment(ell,h,case,mode,m):
    a,b=0,ell//2
    log2=arb(2).log()
    if case=="power":
        # g(t)=t^p, P=1+u+u^2/4.  g(P)=(1+u/2)^(2p).
        p=ell*7//8
        a=max(0,ell+h-p)
        ref=lg(p)-lg(p-h)+lg(2*(p-h))-lg(2*(p-h)-ell)-ell*log2
        const=lg(ell)+lg(p)
        def shape(k):
            return -lg(ell-2*k)-lg(k)-2*k*log2-lg(p-h-ell+k)
    elif case=="reciprocal":
        # g(t)=1/(1-t), P=u+2u^2. Partial fractions at 1/2 and -1.
        assert h<=1
        s=(-1)**ell
        tiny=arb((s,-ell))
        val=(2+tiny)/3 if h==0 else (4*(ell+1)+4*(2+tiny)/3+(ell+1)*tiny)/9
        ref=lg(ell)+ell*log2+val.log()
        const=lg(ell)
        def shape(k):
            return -lg(ell-2*k)-lg(k)+k*log2+lg(ell-k+h)
    elif case=="flat":
        a,b=0,ell;ref=arb(ell+1).log();const=arb(0)
        def shape(k):return arb(0)
    elif case=="needle":
        a,b=0,ell;c=ell//7
        const=arb(0);ref=arb(0,(1,-3000))
        def shape(k):return -arb(abs(k-c))*3000
    else:raise ValueError()
    step=(1+arb(1)/m).log()
    def oracle(k):return shape(k)-noise(k,mode,step)
    v,calls,p,sides=side_sum(a,b,oracle,m)
    err=(v+const-ref).expm1()
    assert err.rad()<arb((1,-110))
    assert err<0 and err>-arb(32)/m
    return dict(case=case,l=ell,h=h,mode=mode,m=m,terms=b-a+1,queries=calls,peak=p,sides=sides,
                log_ref=ref.str(65,more=True),log_estimate=(v+const).str(65,more=True),gap=err.str(15,more=True),rel=float(err.mid()))
if __name__=="__main__":
    rows=[]
    n=2**126+1
    for case in ['power','reciprocal']:
        for ell,h,mode in [(n,0,'parity'),(n,1,'blocks'),(n-1,1,'low'),(n-2,1,'parity')]:
            rows.append(experiment(ell,h,case,mode,512))
    for case in ['flat','needle']:
        rows.append(experiment(n,0,case,'parity',512))
    with open('side.jsonl','w') as f:
        for r in rows:
            print(json.dumps(r),file=f)
            print(r["case"],r["l"]-n,r["h"],r["mode"],r["queries"],r["rel"])

