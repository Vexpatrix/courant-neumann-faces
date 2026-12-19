from roots import *
import sympy as sp
@cache
def poly(k,kind):
    if k==0:return {0:1}
    if k==1:return {'T':{1:1},'U':{1:2},'H':{0:-1,1:2}}[kind]
    a=Counter({i+1:2*v for i,v in poly(k-1,kind).items()})
    a.subtract(poly(k-2,kind))
    return {i:v for i,v in a.items() if v}
def trace(a,kind):
    P=Counter()
    for h,k,l in permutations(range(3)):
        v,w=poly(a[k],kind),poly(a[l],kind)
        if kind=='U':
            for r,b in poly(a[h],kind).items():
                for i,y in v.items():
                    for j,z in w.items():P[r+i,j]+=b*y*z
        else:
            s=1 if (k-h)%3==1 else -1
            for i,y in v.items():
                for j,z in w.items():P[i,j]+=s*y*z
    return {x:y for x,y in P.items() if y}
def hull(S):
    def half(A):
        h=[]
        for x,y in A:
            while len(h)>1:
                (a,b),(c,d)=h[-2:]
                if (c-a)*(y-b)>(d-b)*(x-a):break
                h.pop()
            h.append((x,y))
        return h[:-1]
    v=sorted(set(S))
    return half(v)+half(reversed(v)) if len(v)>1 else v
def area2(H):return sum(a*d-b*c for (a,b),(c,d) in zip(H,H[1:]+H[:1]))
def deg(P,j,s):
    a=Counter()
    for x,y in P.items():
        if s:a[x[1-j]]+=y*s**x[j]
        else:a[sum(x)]+=y
    return max([0]+[i for i,v in a.items() if v])
def budget(A,kind):
    F=[trace(x,kind) for x in A]
    sides=[(j,s) for j in (0,1) for s in (-1,1)]
    K=[];W=[]
    def degrees(F,s):return [max(deg(p,*z) for p in F) for z in s]
    for j in range(2):
        D=[{(i-(j==0),k-(j==1)):x[j]*v for x,v in p.items() for i,k in [x] if x[j]} for p in F]
        K.append(hull([(0,0)]+[z for p in D for i,k in p for z in ((i,0),(i,k),(0,k))]))
        W.append(sum(degrees(D,sides))//2)
    M=area2(hull(add(x,y) for x in K[0] for y in K[1]))-sum(map(area2,K))
    assert M%2==0
    ext=(M//2+min(W))//2
    if kind!='U':return ext//2+max(max(x) for x in A)-1
    return ext+sum(degrees(F,sides+[(0,0)]))+5
def fixed(A,wall):
    t=sp.Symbol('t')
    C=[]
    for x in A:
        v=0
        for i,j,k in permutations(range(3)):
            s=(-1)**(x[k]-(1 if wall else 0))
            if not wall and (j-i)%3!=1:s=-s
            family='U' if wall else 'T'
            def pp(i,t):return sum(a*t**j for j,a in poly(x[i]-int(wall),family).items())
            v+=s*pp(i,t)*pp(j,0)*pp(k,t)
        C.append(sp.Poly(v,t))
    rank=sp.Matrix([[p.nth(j) for j in range(50)] for p in C]).rank()
    return int(rank==len(A))
def census(t):
    S=defaultdict(list);wall=t=='W3';top=1600 if t in ['W3','E3'] else 576
    for b in ([0,1] if t=='X3' else [int(t=='H3')]):
        for x in (multisets if wall else combinations)(range(int(wall),isqrt(top)+1),3):
            c=Q(sq([2*i+b for i in x]),4)
            if c<top:S[c].append(x)
    n=1;sector=[1,1];count=0
    for c,A in sorted(S.items()):
        half=c.denominator==4
        k=int(c%2);r=ball(c).sqrt()
        R=r**3/(8*pi)*(1+(t=='X3'))
        if wall:coarse=pi*arb(2).sqrt()/4*r**2+arb(5)/4*(1+arb(2).sqrt()+arb(3).sqrt())*r+3
        else:coarse=(pi*r*r/8+r+arb('1.5'))*(1 if t=='H3' else 2)/2
        if R+coarse>=n:
            kind='U' if wall else ('H' if half else 'T')
            B=budget([tuple(i-1 for i in a) for a in A] if wall else A,kind)
            price=B*(2 if t in ('X3','E3') else 1)
            y=R+arb(price)/2
            if wall:y=y.min((6*R+2*price)/5)
            if y>=n:
                count+=1
                b=2*sector[k] if t in ['E3','W3'] else 10**6
                if b<=n and k and t in ['E3','W3']:b-=fixed(A,wall)
                if not k and n%2 and t in ['E3','W3']:b=min(b,n-1)
                yield c,n,A,R,price,b
            else:assert y<n
        else:assert R+coarse<n
        n+=len(A);sector[k]+=len(A)
def basis(t,c,A):
    modes=[]
    for a in A:
        F=Counter()
        if t in ['W3','N3']:
            for x in permutations(a):
                z=[range(1-i,i,2) if t=='W3' else [-i,i] for i in x]
                for u in product(*z):F[u]+=1
        else:
            half=int(c.denominator==4)
            x=tuple(2*i+half for i in reversed(a))
            if t=='H3':
                for y,v in char('B3',x,(5,3,1)).items():
                    assert all(i%2==0 for i in y)
                    F[y]+=v*(-1)**(sum(y)//2%2)
            else:
                F.update(char('D3',x,(4,2,0)))
        G=Counter()
        for y,v in F.items():G[max(y,tuple(-i for i in y))]+=v
        modes.append((0,dict(G)))
    return (2 if t in ['N3','W3'] else 4),modes
