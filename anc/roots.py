"""Alcove spectra and character computation by multiplying orbit sums by a denominator."""
from fractions import Fraction as Q
from itertools import combinations,combinations_with_replacement as multisets,product,permutations
from math import factorial,prod,isqrt
from collections import Counter,defaultdict
from functools import cache
from flint import arb,ctx
ctx.prec=112
pi=arb.pi()
def ball(x):
    x=Q(x)
    return arb(x.numerator)/x.denominator
def high(x):
    v=float(x.upper())
    if not arb(v)>=x: v=__import__('math').nextafter(v,float('inf'))
    assert arb(v)>=x
    return v
def sq(v):return sum(i*i for i in v)
def add(u,v,s=1):return tuple(i+s*j for i,j in zip(u,v,strict=True))
def dot(u,v):return sum(i*j for i,j in zip(u,v,strict=True))
def roots(t):
    r=int(t[1]); n=r+(t[0]=='A')
    e=[tuple(int(i==j) for i in range(n)) for j in range(n)]
    a=[add(i,j,-1) for i,j in zip(e,e[1:])]
    if t[0]=='D':return a+[add(e[-2],e[-1])]
    if t[0]=='A':return a
    return a+[e[-1]]
def bounce(x,a):
    q,r=divmod(2*dot(a,x),sq(a))
    assert not r
    return add(x,a,-q)
@cache
def orbit(t,x):
    seen={x}; todo=[x]; R=roots(t)
    while todo:
        y=todo.pop()
        for a in R:
            z=bounce(y,a)
            if z not in seen:seen.add(z);todo.append(z)
    return sorted(seen)
def fold(t,x):
    s=1; R=roots(t)
    while True:
        for a in R:
            p=dot(x,a)
            if p==0:return x,0
            if p<0:x=bounce(x,a);s=-s;break
        else:return x,s
@cache
def char(t,x,rho):
    m=add(x,rho,-1)
    out=Counter(orbit(t,m)); deficit=Counter({x:1})
    for y in out:
        z,s=fold(t,add(y,rho))
        if s:deficit[z]-=s
    for z,k in deficit.items():
        if k:
            assert sq(z)<sq(x)
            for y,h in char(t,z,rho).items():out[y]+=k*h
    assert min(out.values())>=0
    return +out
j=arb('3.8317059702075123156')
assert j.bessel_j(1)>0 and (j+arb('1e-19')).bessel_j(1)<0
def ratio(t,c):
    r=int(t[1])
    V=(arb(r+1).sqrt()/factorial(r+1) if t[0]=='A' else
       arb(1)/576 if t[0]=='F' else arb(dict(B=2,D=4,C=1)[t[0]])/(2**r*factorial(r)))
    return V*(6*ball(c)*ball(c).sqrt()/pi if r==3 else 32*pi**2*ball(c)**2/j**4)
