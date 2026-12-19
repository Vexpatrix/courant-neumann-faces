from roots import *
from pathlib import Path
import numpy as np, cupy as cp
module=cp.RawModule(code=Path("sign.cu").read_text(),options=('--fmad=false',))
def kernel(fn,n,*args,b=1):
    module.get_function(fn)(((n+127)//128,b),(128,),tuple(np.int32(x) if type(x)==int else x for x in args))
def gpu(a):
    return cp.asarray(np.ascontiguousarray(a,dtype=np.int32))
def low(x):return -high(-x)
@cache
def trig(P,s,D):
    tab=[]
    for j in range(P):
        x=arb(2*j)/P
        y=D*(x.sin_pi() if s else x.cos_pi())
        k=round(float(y))
        assert abs(y-k)<1 and abs(k)<=D
        tab.append(k)
    return gpu(tab)
def mesh(t,m):
    assert t in ['H3', 'X3', 'E3', 'W3', 'Y3', 'Z3', 'N3']
    r=int(t[1]); typ=t[0]
    a=np.array(list(multisets(range(m),r)),dtype=np.int32)[:,::-1].copy()
    f=np.ones(len(a),np.int32);run=f.copy()
    for j in range(1,r):
        run=1+(a[:,j]==a[:,j-1])*run
        f*=run
    w=factorial(r)//f
    face=np.zeros(len(a),np.int32)
    if typ in 'EHX':face+=(a[:,-1]==0)
    if typ in 'E':face+=2*(a[:,0]==m-1)
    if typ=='W':face=(a[:,0]==a[:,1]).astype(np.int32)+2*(a[:,1]==a[:,2])
    if t in ('N3','Y3'):
        face=(a[:,-1]==0).astype(np.int32)+2*(a[:,0]==m-1)+4*(a[:,0]==a[:,1])+8*(a[:,1]==a[:,2])
    if typ in 'BDXZ':
        z=a.copy();z[:,0]=2*m-1-z[:,0]
        a=np.vstack([a,z]);w=np.tile(w,2);face=np.tile(face,2)
    if t=='Z3':
        face=(a[:,-1]==0).astype(np.int32)+2*(a[:,0]+a[:,1]==2*m-1)+4*(a[:,0]==a[:,1])+8*(a[:,1]==a[:,2])
    if typ=='D':
        z=a.copy();z[:,-1]=-1-z[:,-1]
        a=np.vstack([a,z]);w=np.tile(w,2);face=np.tile(face,2)
    assert w.sum()==(len(w)//len(f))*m**r and w.sum()<2**31
    # sparse Cartesian index in a padded rectangular array
    offset=a.min(axis=0)
    dims=a.max(axis=0)-offset+2
    st=np.cumprod([1]+list(dims[:-1]),dtype=np.int64).astype(np.int32)
    assert np.prod(dims)<2**31
    idx=np.full(np.prod(dims),-1,np.int32)
    base=(a-offset)@st
    idx[base]=np.arange(len(base),dtype=np.int32)
    nbr=gpu([idx[base+h] for h in st])
    idx.fill(-1)
    shifts=[int(np.dot(st,z)) for z in product(range(2),repeat=r)]
    for h in shifts:idx[base+h]=0
    used=np.flatnonzero(idx==0).astype(np.int32)
    idx[used]=np.arange(len(used),dtype=np.int32)
    corners=gpu([idx[base+h] for h in shifts])
    q=gpu([used//h%k+v for h,k,v in zip(st,dims,offset)])
    return q,corners,nbr,gpu(w),gpu(face),int(w.sum())
class Grid:
    def __init__(self,t,R,series,m,p=2):
        den,modes=series
        self.m=m; self.t=t
        r=self.r=int(t[1]); self.d=len(modes)
        self.R=Q(high(R))
        P=den*m
        q,self.corners,self.nbr,self.w,self.face,self.units=mesh(t,m)
        self.nc=nc=len(self.w); self.nv=nv=q.shape[1]
        assert nc*(1<<r)<2**31
        hs=[h for l in range(p+1) for h in multisets(range(r),l)]
        self.nh=nh=len(hs);assert nh<=36 and nv*nh*self.d<2**31
        nxt=[hs.index(tuple(sorted((*h,k)))) for h in hs if len(h)<p for k in range(r)]
        self.nxt=gpu(nxt); self.prev=len(nxt)//r
        self.data=cp.empty((self.d,nh,nv,2),cp.float64)
        eta=(2*pi/P)**2/8
        self.tails=[]
        for l,(s,F) in enumerate(modes):
            assert len(F)>0 and all(type(i)==int for v in F for i in v)
            self.tails.append(eta**(p+1)*sum(abs(v)*sq(x)**(p+1) for x,v in F.items()))
            f=gpu(list(F))
            assert max(map(lambda x:sum(map(abs,x)),F))*2*m<2**30
            A=[[v*prod(x[j]**2 for j in h) for x,v in F.items()] for h in hs]
            assert len(F)*nh<2**31
            B=[sum(map(abs,a)) for a in A]
            D=1<<min(30,62-max(B).bit_length())
            assert max(B)*D<2**63
            scales=[]
            for h,z in zip(hs,B):
                k=eta**len(h)/D
                scales.append([low(k),high(k),high(k*z),0.])
            kernel("sample",nv,q,f,cp.asarray(A,cp.int64),trig(P,s,D),cp.asarray(scales),self.data[l],nv,len(F),nh,P,r,b=nh)
        self.ids=cp.arange(nc,dtype=cp.int32)
        self.marks=cp.empty_like(self.ids)
        self.blend=cp.empty_like(self.data[0])
        cp.cuda.Stream.null.synchronize()
    def signs(self,L,H):
        a=np.array([L,H],np.float64)
        assert all(Q(float(y))==x for x,y in zip((*L,*H),a.flat)) and np.all(a[0]<=a[1])
        tail=high(sum(ball(max(abs(x),abs(y)))*u for x,y,u in zip(L,H,self.tails,strict=True)))
        n=self.nh*self.nv
        kernel('mix',n,self.data,cp.asarray(a),self.blend,n,self.d)
        kernel('certify',self.nc,self.blend,self.corners,self.nxt,self.marks,self.nc,self.nv,self.r,self.nh,self.prev,np.float64(tail))
    def link(self,code=0):
        p=self.ids.copy()
        n=self.nc
        kernel("linkgrid",n,self.nbr,self.marks,p,n,self.r,code)
        z=cp.zeros((3,n),cp.int32)
        kernel("volumes",n,p,self.marks,self.w,self.face,*z,n,code)
        return p,z
    def basic(self,L,H,extras=False):
        self.signs(L,H)
        p,z=self.link()
        if not extras:
            use=(z[2]!=0)&(z[0]>int(self.units/self.R))
            V,K=cp.stack([cp.where(use,z[0],0).sum(),use.sum()]).get().tolist()
            return K+int(self.R*(self.units-V)/self.units)
        return self.charges(p,z)
    def charge(self,v,f):
        mult=[1,2,4,8,16][int(f).bit_count()]
        if self.t=='W3' and f==3:mult=6
        if self.t=='Y3':
            mult=[1,2,2,6,2,4,6,24,2,6,4,24,6,24,24,0][f]
            if f==15:return int(self.torus*v/self.units)
        if self.t=='Z3':
            mult=[1,2,2,4,2,4,4,8,2,8,6,48,6,48,24,0][f]
            if f==15:return int(self.torus*v/self.units)
        if self.t=='N3':
            # bits 1 zero, 2 pi, 4 upper order, 8 lower order
            mult=[1,2,2,4,2,4,8,16,2,8,4,16,6,48,48,0][f]
            if f==15:return int(self.torus*v/self.units)
        return int(self.R*mult*v/self.units)
    def charges(self,p,z):
        # integer components. Can retain all or only those saving volume.
        q=z[:,z[0]>0].get().T.tolist()
        ans=10**8
        for cut in [0,int(self.units/self.R),int(self.units/(self.R*100)),1]:
            big=[v for v,f,s in q if s and v>cut]
            n=len(big);left=self.units-sum(big)
            if hasattr(self,'torus') and self.t in ('N3','Y3','Z3'):
                ans=min(ans,n+int(self.torus*left/self.units))
            if not cut:
                ans=min(ans,n+sum(self.charge(v,f) for v,f,s in q if not s))
            price=getattr(self,'price',0)
            if self.t not in ('N3','Y3','Z3'):
                ans=min(ans,n+int(self.R*left/self.units+Q(price,2)))
                if self.t=='W3':ans=min(ans,n+int((6*self.R*left/self.units+2*price)/5))
        bound=0
        for s in [-1,1]:
            ptr,b=self.link(s)
            # count all definite components of this sign within each possible cluster
            ix=cp.flatnonzero(z[2]==s)
            b[2].fill(0)
            cp.add.at(b[2],ptr[ix],0) # clear before accumulating actual roots
            if ix.size:
                x=ix
                while True:
                    y=ptr[x]
                    if bool(cp.all(y==x)):break
                    x=y
                cp.add.at(b[2],x,1)
            save=cp.zeros_like(self.ids)
            if ix.size:cp.add.at(save,x,z[0,ix])
            for v,f,k,a in cp.vstack((b,save))[:,b[0]>0].get().T.tolist():
                bound+=min(self.charge(v,f),k+self.charge(v-a,f))
        return min(ans,bound)
