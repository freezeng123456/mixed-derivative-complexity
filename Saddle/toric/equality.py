"""Exact support tests and ball enclosures for V=(2,5,3) with changing lattice period.
Run with python-flint 0.9.0 and sympy. Writes equality.jsonl.
"""
from flint import arb,ctx
import sympy as S
import json
ctx.prec=384
m=17
n=2**(6*m)
Q=2**(5*m)
x=S.Symbol('x')
def threshold():
    # At positive scalar tilt x, C_*=inf(1+mean²/variance) of the degrees.
    A=2*Q+3*x+5*Q*x**3
    B=Q*x+9*Q**2*x**3+4*Q*x**4
    deriv=S.Poly(2*A.diff(x)*B-A*B.diff(x),x)
    assert deriv.count_roots(0,S.oo)==1
    l,r=0,2**300
    assert deriv.eval(0)<0<deriv.eval(1)
    for i in range(300):
        j=(l+r)//2
        if deriv.eval(S.Rational(j,2**300))>0:r=j
        else:l=j
    z=arb((l,-300),(1,-300))
    c=1+(2*Q+3*z+5*Q*z**3)**2/(Q*z+9*Q**2*z**3+4*Q*z**4)
    assert c>arb(49)/9 and c<6
    return c
def tilt(s):
    u=n-2*s
    assert 0<u<3*s
    # (3s−u)Q t³ + (s−u)t − u Q = 0, one sign change.
    def p(j):
        return (3*s-u)*Q*j**3+(s-u)*j*(1<<600)-u*Q*(1<<900)
    lo=0;hi=1<<300
    while p(hi)<0:hi*=2
    while hi-lo>1:
        mid=(lo+hi)//2
        if p(mid)<0:lo=mid
        else:hi=mid
    t=arb((lo,-300),(1,-300));den=1+t**3+t/Q
    a=s/den;b=a*t**3;c=a*t/Q
    assert (a+b+c).contains(s) and (2*a+5*b+3*c).contains(n)
    return [a,b,c],s*(arb(s).log()-1-den.log())+u*t.log()
def exact(s):
    # Nonnegative counts i,j,k at degrees 2,5,3. Consecutive k are three apart.
    u=n-2*s;k=u%3;j=(u-k)//3;i=s-j-k
    if min(i,j,k)<0:return None,0
    base=-arb(Q).log()*k-sum(arb(t+1).lgamma() for t in (i,j,k))
    c=arb(1);tot=arb(1);steps=1
    while j>0 and i>=2:
        ratio=arb(j*i*(i-1))/(Q**3*(k+1)*(k+2)*(k+3))
        c*=ratio
        if ratio<arb(1)/2 and c<tot*arb((1,-155)):
            tot+=arb(0,(2*c).abs_upper())
            break
        tot+=c;steps+=1
        i-=2;j-=1;k+=3
    return base+tot.log(),steps
def jet(s,c,t0):
    # Positive values through n. Shift upward slopes only at t0.
    r=(c/t0).log1p()-c*(1/arb(t0+13)).log1p()
    return c*(arb(s+14).lgamma()-arb(14).lgamma())+max(0,s-t0)*r
def summary(a):
    return a.str(29,more=True)
def evaluate(s,label,c,t0):
    vals,F=tilt(s);t,it=exact(s)
    row=dict(order=s,region=label,real=[summary(x) for x in vals],terms=it,
             residue=(n-2*s)%3,positive=t is not None)
    if t is not None:
        p=t+F
        assert p.is_finite() and p<0 and p.rad()<arb((1,-118))
        row['log_mass']=summary(p);row['log_summand']=summary(t+jet(s,c,t0))
    else:p=None
    return row,p
if __name__=='__main__':
    a=threshold();t=n//2-2**m
    print("threshold increment above 49/9",(a-arb(49)/9).str(15))
    bound=(a/t).log1p()
    curvature=jet(t-1,a,t)+jet(t+1,a,t)-2*jet(t,a,t)
    assert curvature.overlaps(bound)
    print("jet equality index",t,"log curvature",bound.str(15))
    data=[];lp={}
    for region,indices in [('hole',[(n+1)//5]),('forced',[n//2-1]),
        ('rare',[t-j for j in range(6)]),('central',[2*n//7-j for j in range(3)])]:
        for s in indices:
            row,p=evaluate(s,region,a,t);lp[s]=p;data.append(row)
    assert lp[(n+1)//5] is None and all(r['positive'] for r in data[1:])
    print("integer hole",(n+1)//5,"real support",data[0]['real'])
    print("forced endpoint-near case",data[1]["terms"],"term")
    for region in ['rare','central']:
        block=[r for r in data if r['region']==region]
        print(region,"third mean",block[0]['real'][2],"max terms computed",max(r['terms'] for r in block))
    print("rare mass spread first three orders",((max(lp[t-i] for i in range(3))-min(lp[t-i] for i in range(3))).exp()).str(15))
    print("same residue max relative difference",max(abs((lp[t-i]-lp[t-i-3]).expm1()) for i in range(3)).str(15))
    b=2*n//7
    print("central consecutive max relative difference",max(abs((lp[b-i]-lp[b-i-1]).expm1()) for i in range(2)).str(15))
    with open('equality.jsonl','w') as f:
        for row in data:print(json.dumps(row),file=f)

