from roots import *
def spectra(t):
    S=defaultdict(list)
    if t=='Z3':
        for a in multisets(range(4),3):
            for h in (0,1):
                x=tuple(2*k+h for k in a);c=Q(sq(x),4)
                if c<=14:S[c].append(x)
    else:
        for a in multisets(range(7),3):
            x=tuple(4*k-sum(a) for k in (*reversed(a),0));c=Q(sq(x),16)
            if c<=20:S[c].append(x)
    n=1;sector=[1,1]
    for c,A in sorted(S.items()):
        modes=[]
        if t=='Z3':
            for x in A:modes.append((0,{v:1 for v in orbit('B3',x)}))
            R=ratio('B3',c);tor=Q(high(48*ratio('B3',c+Q(11,16))))
        else:
            for x in A:
                y=tuple(-j for j in reversed(x))
                if x>=y:
                    for s in range(1+int(x!=y)):modes.append((s,{v[:3]:1 for v in orbit('A3',x)}))
            R=ratio('A3',c);tor=Q(high(24*ratio('A3',c+Q(5,8))))
        k=A[0][0]%2
        assert len(modes)==len(A) and all(x[0]%2==k for x in A)
        if t=='Z3' or c>6:yield c,n,R,tor,(4,modes),min(n-int(k and n%2),2*sector[k])
        n+=len(A);sector[k]+=len(A)
    assert n==dict(Y3=60,Z3=25)[t]
