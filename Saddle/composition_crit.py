"""Independent exact checks for the composition identity and the annulus rule."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import factorial as fac, prod

def poly_check():
    checked = 0
    for N in [(1,1), (1,3), (2,3), (3,3)]:
        a=(F(2,3), F(5,4))
        for q11,q12,q22 in [(0,0,0),(0,2,0),(2,0,3),(1,2,5),(0,0,2)]:
            A={(1,0):a[0],(0,1):a[1],(2,0):F(q11,2),(1,1):F(q12),(0,2):F(q22,2)}
            # Truncated direct powers of P-c.
            powers=[{(0,0):F(1)}]
            for _ in range(sum(N)):
                out={}
                for I,c in powers[-1].items():
                    for J,v in A.items():
                        t=tuple(i+j for i,j in zip(I,J))
                        if all(i<=n for i,n in zip(t,N)):
                            out[t]=out.get(t,0)+c*v
                powers.append(out)
            Q=((q11,q12),(q12,q22))
            @lru_cache(None)
            def mat(U,k):
                if k==0: return F(1)
                if 2*k>len(U): return F(0)
                i=U[0]
                return mat(U[1:],k)+sum(F(Q[i][j])/(a[i]*a[j])*mat(U[1:t]+U[t+1:],k-1)
                                        for t,j in enumerate(U[1:],1))
            for b in product(range(4),repeat=2):
                M=tuple(n-i for n,i in zip(N,b))
                for h in range(4):
                    for G in [lambda j: F(1),lambda j:F(fac(j)),lambda j:F(j==3),lambda j:F(int(j%2==0)*fac(j))]:
                        lhs=prod(map(fac,N))*sum(G(t+h)*P.get(M,0)/fac(t) for t,P in enumerate(powers))
                        rhs=F(0)
                        if min(M)>=0:
                            U=(0,)*M[0]+(1,)*M[1]
                            factor=prod(F(fac(n),fac(m))*a[i]**m for i,(n,m) in enumerate(zip(N,M)))
                            rhs=factor*sum(mat(U,k)*G(len(U)-k+h) for k in range(len(U)//2+1))
                        assert lhs==rhs,(N,b,h,lhs,rhs)
                        checked+=1
    print('direct polynomial coefficients vs. labeled matchings:',checked)

def annulus(L,f,total,bad,delt):
    R=1+delt
    @lru_cache(None)
    def u(i):
        assert 0<=i<L
        return F(f(i))/(R if bad(i) else 1)
    a,b=0,L-1
    record=[]
    while b-a>=3:
        t=(b-a)//3
        x,y=a+t,b-t
        record.extend([x,y])
        if u(x)<=u(y): a=x+1
        else: b=y-1
    record.extend(range(a,b+1))
    p=max(record,key=u)
    M=u(p)
    q=1
    while F(1,q)>delt/L: q*=2
    def rounded(i):return int(q*min(u(i),M)/M)
    B=q
    bound=0
    for sign,T in [(-1,p),(1,L-1-p)]:
        lo,hi=0,T+1
        while lo+1<hi:
            m=(lo+hi)//2
            if u(p+sign*m)>=M/2: lo=m
            else: hi=m
        d=hi
        bound+=d*M/2
        j=0
        while j*d<T and (R/2)**j>delt*(1-R/2):
            width=max(1,int(delt*d*F(3,2)**j))
            a=j*d
            b=min(T,(j+1)*d)
            while a<b:
                end=min(b,a+width)
                B+=(end-a)*rounded(p+sign*end)
                a=end
            j+=1
    B=F(B,q)*M
    assert bound<=total
    assert (1-12*delt)*total<=B<=total,(L,p,M,B,total)
    assert u.cache_info().currsize <= 16*(L.bit_length()+1//delt)
    return B/total,u.cache_info().currsize

def annulus_check():
    checked=0
    low=1
    for L in range(1,9):
        for Fseq in [[F(1)]*L,[F(101,100)**(-abs(i-(L//4))) for i in range(L)],
                     [F(3,2)**(-abs(i-(L//2))) for i in range(L)]]:
            for bad in product([0,1],repeat=L):
                r,c=annulus(L,Fseq.__getitem__,sum(Fseq),bad.__getitem__,F(1,32))
                low=min(low,r)
                checked+=1
    print('all extreme noise patterns for short intervals:',checked, 'minimum ratio',float(low))
    L=2**200+1
    for label,f,total in [('flat',lambda i:1,L),('decreasing',lambda i:L-i,L*(L+1)//2),
                          ('tent',lambda i:1+min(i,L-1-i),((L+1)//2)**2)]:
        r,c=annulus(L,f,total,lambda i: (i.bit_count() if hasattr(i,'bit_count') else bin(i).count('1'))%2,F(1,64))
        print('2^200+1 indices',label,'point queries',c,'ratio',float(r))
    L=4097
    seq=[F(1,2**abs(i-111)) for i in range(L)]
    r,c=annulus(L,seq.__getitem__,sum(seq),lambda i:i%2,F(1,64))
    print('geometric tails','point queries',c,'ratio',float(r))

if __name__=='__main__':
    poly_check()
    annulus_check()
