"""Quadratic mesh for the log-concave sequence test.
Run with side_test.py in the same directory. m=1/tau (inverse log-query accuracy)."""
from math import isqrt
from functools import lru_cache
from flint import arb
import side_test,json

def grid_sum(lo,hi,oracle,m=512):
    u=lru_cache(None)(oracle)
    sample=[]
    a,b=lo,hi
    while b-a>=3:
        t=(b-a)//3;x=a+t;y=b-t
        sample.extend([x,y])
        if u(x).mid()<=u(y).mid():a=x+1
        else:b=y-1
    sample.extend(range(a,b+1))
    p=max(sample,key=lambda i:u(i).mid());M=u(p)
    total=arb(1);sides=[]
    for sign,l in [(1,hi-p),(-1,p-lo)]:
        if not l:continue
        def inside(i,j):
            return i<=l and u(p+sign*i).mid()>=(M-j*arb(2).log()).mid()
        def height(i):
            y=u(p+sign*i)-M
            if y.mid()>=0:return arb(1)
            return y.exp() if y.mid()>-5000 else arb(0,(1,-7000))
        def interval(i,t,d,j):
            D=t-i
            if D==0:return height(i)
            den=d*16**(j-1)
            k=isqrt((D*m*9**(j-1)-1)//den)+1
            knots=sorted({t-D*z*z//(k*k) for z in range(k+1)})
            v=height(i)
            for x,y in zip(knots,knots[1:]):
                v+=height(y)+(y-x-1)*(height(x)+height(y))/2
            return v
        a,b=0,l+1
        while b-a>1:
            c=(a+b)//2
            if inside(c,1):a=c
            else:b=c
        d=b;w=max(1,d//m);left=1
        sides.append([sign,l,d])
        for j in range(1,1+4*(m-1).bit_length()):
            if j>1 and inside(b,j):
                a,b=b,min(l+1,2*j*d)
                assert not inside(b,j)
                while b-a>w:
                    c=(a+b)//2
                    if inside(c,j):a=c
                    else:b=c
            if left<=a:total+=interval(left,a,d,j)
            if b==l+1:break
            left=b
    return M+total.log(),u.cache_info().misses,p,sides

if __name__=="__main__":
    side_test.side_sum=grid_sum
    n=2**126+1
    rows=[]
    for case in ['power','reciprocal']:
        for ell,h,mode in [(n,0,'parity'),(n,1,'blocks'),(n-1,1,'low'),(n-2,1,'parity')]:
            rows.append(side_test.experiment(ell,h,case,mode,512))
    for case in ['flat','needle']:
        rows.append(side_test.experiment(n,0,case,'parity',512))
    with open('grid.jsonl','w') as f:
        for r in rows:
            print(json.dumps(r),file=f)
            print(r['case'],r['l']-n,r['h'],r['mode'],r['queries'],r['rel'])

