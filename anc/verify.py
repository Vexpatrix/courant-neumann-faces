"""Run with python -B verify.py from the directory containing the data."""
if not __debug__:raise RuntimeError("Enable assertions")
from walk import walk_grid
from math import comb
from grid import *
import sys,json
def charts(t,f,c):
    den,modes=f
    d=len(modes)
    for h in range(d):
        L=[-1.]*d;H=[1.]*d;L[h]=1.
        yield L,H

boxes=json.loads(Path('boxes.json').read_text())
from mixed import census,basis
from arithmetic import arithmetic
rows=[]
def report(t,c,n,d,b,method,k=0):
    assert 0<b<=n,(t,c,n,d,b,method)
    rows.append([t,str(c),n,d,b,'yes' if b==n else 'no',method,k])
def tiles(t,c,n,f,R,tor=0,price=0):
    key=f"{t}_{c}"
    walk,rec=boxes.pop(key)
    assert rec and all(0<b<n and m>1 for m,L,H,b in rec)
    d=len(f[1])
    tree={(tuple(L),tuple(H)) for m,L,H,b in rec}
    assert len(tree)==len(rec)
    def descend(L,H,h=0):
        z=tuple(L),tuple(H)
        if z in tree:tree.remove(z);return
        j=max(range(d),key=lambda j:H[j]-L[j])
        assert H[j]>L[j] and h<100,(key,L,H)
        U=H.copy();V=L.copy();U[j]=V[j]=(L[j]+H[j])/2
        assert Q(U[j])==(Q(L[j])+Q(H[j]))/2
        descend(L,U,h+1);descend(V,H,h+1)
    for L,H in charts(t,f,c):descend(L,H)
    assert not tree,key
    worst=0
    for mesh in sorted({r[0] for r in rec}):
        if walk:cb=walk_grid(t,c,f,R,tor,mesh,n)
        else:
            g=Grid(t,R,f,mesh,2)
            g.price=price
            if tor:g.torus=tor
            cb=lambda L,H:g.basic(L,H,True)
        for m,L,H,b in rec:
            if m==mesh:
                v=cb(L,H)
                assert 0<v<n,(key,m,L,H,v)
                worst=max(worst,v)
        if not walk:del g
        del cb
    report(t,c,n,d,worst,'walk' if walk else 'volume',len(rec))
def main():
    arithmetic()
    for t in 'H3 X3 E3 W3'.split():
        for c,n,A,R,B,b in census(t):
            if n<=2 or t=='W3' and c==9:report(t,c,n,len(A),n,'explicit')
            elif b<n:report(t,c,n,len(A),b,'involution')
            elif t=='W3' and len(A)==1 and (min(A[0])==max(A[0]) or c==24):
                report(t,c,n,1,8 if c==24 else comb(A[0][0]+2,3),'products')
            else:tiles(t,c,n,basis(t,c,A),R,price=B)
    for t in ['Y3','N3']:
        levels=defaultdict(list)
        if t=='Y3':
            for a in multisets(range(5),3):
                x=tuple(4*i-sum(a) for i in (*reversed(a),0))
                if sq(x)<=96:levels[Q(sq(x),16)].append(x)
        else:
            for x in multisets(range(8),3):
                if sq(x)<=50:levels[Q(sq(x))].append(x)
        n=1;sector=[1,1]
        for c,A in sorted(levels.items()):
            k=int(c)%2;b=n
            if t=='N3':
                b=min(n,2*sector[k],n-int(k and n%2))
            if n<=(2 if t=='Y3' else 4) or t=='Y3' and c==2:report(t,c,n,len(A),n,'explicit')
            elif b<n:report(t,c,n,len(A),b,'involution')
            elif t=='N3' and c in [11,12,48]:report(t,c,n,1,{11:8,12:10,48:35}[c],'products')
            elif t=='N3':
                tiles(t,c,n,basis(t,c,A),ratio('C3',c),Q(high(48*ratio('C3',c+Q(3,4)))))
            else:
                modes=[]
                for x in A:
                    y=tuple(-j for j in reversed(x))
                    if x>=y:
                        for s in range(1+int(x!=y)):modes.append((s,{v[:3]:1 for v in orbit('A3',x)}))
                tiles(t,c,n,(4,modes),ratio('A3',c),Q(high(24*ratio('A3',c+Q(5,8)))))
            n+=len(A);sector[k]+=len(A)
        assert n==dict(Y3=16,N3=62)[t]
    from neumann import spectra
    for t in ('Y3','Z3'):
        for c,n,R,tor,f,b in spectra(t):
            if t=='Z3' and n in (1,2,4):report(t,c,n,len(f[1]),n,'explicit')
            elif b<n:report(t,c,n,len(f[1]),b,'involution')
            else:tiles(t,c,n,f,R,tor)
    assert not boxes
    assert len(set((r[0],r[1]) for r in rows))==len(rows)
    rows.sort(key=lambda r:(r[0],r[2]))
    for t,k in Counter(r[0] for r in rows).items():
        a=[r for r in rows if r[0]==t]
        print(t,k,sum(r[-1] for r in a),[(r[1],r[2]) for r in a if r[5]=='yes'])
    print('total',len(rows),sum(r[-1] for r in rows))
    assert len(rows)==303 and sum(r[-1] for r in rows)==2503
    if '--list' in sys.argv:
        for row in rows:print(*row)
if __name__=='__main__':main()
