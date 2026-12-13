"""At a binary order, public formulas for three transition examples.
Uses grid_test and side_test in the same directory, python-flint 0.9.0.
All P(x)=x+x²/2. Evaluate the required jet separately in logs before
multiplying by the matching count. The cutoff interval never expands.
"""
from flint import arb,ctx
from grid_test import grid_sum
from side_test import noise
from functools import lru_cache
from fractions import Fraction as F
import json
ctx.prec=640
n=2**128;c=n//4;d=n//64
root=2**64;H=2**96;w=8*root
step=(1+arb(1)/1024).log()
ln2=arb(2).log();lg=(arb(n)+1).lgamma()
@lru_cache(None)
def logm(k):return lg-(arb(n-2*k)+1).lgamma()-k*ln2-(arb(k)+1).lgamma()
def jet(j,profile):
    k=n-j;x=k-c
    assert abs(x)<=d
    if profile=='subcritical':
        weight=-arb(16*x*x)/n
    elif profile=='critical':
        weight=-arb(64*x**4)/n**3-arb(128*x*x)/n**2
    elif profile=='dip':
        t=(x+d)%w
        weight=(1-arb(2*t*(w-t))/w**2).log()
    elif profile=='flat':weight=arb(0)
    return weight-logm(k)
def check():
    # All interior indices in the band obey 1/5 n < k, t>2/5 n, j>2/3 n.
    # log m²/(m- m+) <= 9/j+ 300 x²/n³+ 40/n².
    # log(1+9/j) >= 9/j-92/n². Endpoints have a zero neighbor.
    assert 16/(F(1,5)*F(2,5)*F(2,3))<=300
    assert F(6*n*n,1)/(F(2*n,5)*(F(2*n,5)-1)) < 40
    assert F(81*9,8)<92
    assert F(27,2)+F(300,64**2)+F(40,n)<32
    assert 12*64>=300 and 2*128>=40+92
    # log(1+9.5/j) - log(1+9/j)>=0.49/n
    # The periodic log dip has upward second differences at most 8/w².
    assert F(300,64**2)+F(40+92,n)+F(8*n,w*w)<F(49,100)
    assert F(n,2*n+19)>F(49,100)
    assert (2*d)%w==0
def truth(profile):
    # For a smooth even decreasing profile, the lattice sum over the band
    # differs from the full integral by <=1 plus the omitted integral tail.
    if profile=='subcritical':
        area=arb.pi().sqrt()*root/4
        # 2 int_d^∞ exp(−16 x²/n) dx <= n/(16d) exp(−16d²/n) < 1.
        assert 16*d*d>100*n and n<100*d
        return (area+arb(0,2)).log()
    if profile=='critical':
        area=arb(1/4).gamma()*H/(2*arb(64)**arb(1/4))
        # Drop the quadratic suppression using 1−exp(−u)≤u and integrate
        # the second moment. Twice the omitted integral is <1 by x⁴≥d³x.
        loss=arb(128)*H**3/(n**2)*arb(3/4).gamma()/(2*arb(64)**arb(3/4))
        assert 64*d**4>100*n**3 and n**3<1000000*d**3
        return (area+arb(0,loss.upper()+2)).log()
    if profile=='flat':return arb(2*d+1).log()
    copies=2*d//w
    # ∑_{t=0}^{w−1} t(w−t) = w(w²−1)/6
    return (arb(2*d+1)-arb(copies)*(w*w-1)/(3*w)).log()
if __name__=='__main__':
    check()
    rows=[]
    for tag in ['subcritical','critical']:
        def measured(k):
            return logm(k)+jet(n-k,tag)-noise(k,'blocks',step)
        estimate,calls,mode,sides=grid_sum(c-d,c+d,measured,1024)
        ref=truth(tag)
        error=(estimate-ref).expm1()
        assert abs(error)<arb(1)/100
        rows.append(dict(case=tag,queries=calls,peak=mode,half_height=sides,n=n,
                         ref_log=ref.str(28,more=True),computed_log=estimate.str(28,more=True),gap=error.str(12,more=True)))
    # The formulas coincide at every period boundary. Verify both ends and
    # separated interior knots numerically, then use divisibility for all knots.
    for r in (0,1,19,d//w,2*d//w):
        k=c-d+r*w
        assert jet(n-k,'dip').overlaps(jet(n-k,'flat'))
    gap=(truth('dip')-truth('flat')).expm1()
    assert (gap+arb(1)/3).abs_upper()<arb((1,-110))
    rows.append(dict(case='supercritical',equal_knots=2*d//w+1,period=w,relative_mass_change=gap.str(33)))
    with open('threshold.jsonl','w') as f:
        for row in rows:
            print(json.dumps(row),file=f)
            print(row['case'], row.get('queries',row.get('equal_knots')),row.get('gap',row.get('relative_mass_change')))

