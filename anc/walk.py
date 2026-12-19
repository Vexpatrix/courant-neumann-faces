from roots import *
from grid import Grid,cp,np
program=cp.RawModule(code=r"""
extern "C" __global__ void step(const int *nbr,const int *grad,const int *z,int *out,int n,int r){
 int i=blockIdx.x*blockDim.x+threadIdx.x;
 if(i>=n)return;
 int ok=z[i];
 for(int k=0;k<2*r && ok!=3;k++){
    int j=nbr[k*n+i];
    int d=(k<r?1:-1)*grad[(k%r)*n+i];
    if(j>=0 && d)ok|=(z[j]&(d>0?1:2));
 }
 out[i]=ok;
}
""")
def walk_grid(t,c,f,R,tor,m,target):
    g=Grid(t,R,f,m)
    g.torus=tor
    grads=[]
    for j in range(g.r):
        a=[(1-s,{v:(1 if s else -1)*v[j]*k for v,k in p.items()}) for s,p in f[1]]
        grads.append(Grid(t,R,(f[0],a),m,1))
    nbr=g.nbr.copy()
    neg=cp.full_like(nbr,-1)
    for i in range(g.r):
        mask=nbr[i]>=0
        neg[i,nbr[i,mask]]=g.ids[mask]
    nbr=cp.vstack((nbr,neg))
    def calc(L,H):
        g.signs(L,H)
        orig=g.marks
        p,z=g.link()
        # map to the least index, for deciding which small components to omit
        while True:
            u=p[p]
            if bool(cp.all(u==p)):break
            p=u
        for a in grads:a.signs(L,H)
        v=cp.stack([a.marks for a in grads])
        n=g.nc
        ans=10000
        for cut in (0,3,int(g.units/tor/6)):
            keep=(orig!=0)&(z[0,p]>cut)
            K=int(cp.count_nonzero((z[2]!=0)&(z[0]>cut)))
            if K>=ans:continue
            ok=cp.where(keep,cp.int32(3),cp.int32(0))
            b=cp.empty_like(ok)
            for _ in range(12):
                program.get_function('step')(((n+127)//128,),(128,),(nbr,v,ok,b,np.int32(n),np.int32(g.r)))
                ok,b=b,ok
            g.marks=(ok==3).astype(cp.int32)
            _,y=g.link()
            a=y[:,(y[2]==0)&(y[0]>0)].get().T.tolist()
            ans=min(ans,K+sum(g.charge(v0,h) for v0,h,_ in a))
            if t in ('N3','Y3','Z3'):
                assert tor>0
                ans=min(ans,K+int(tor*sum(v0 for v0,_,_ in a)/g.units))
            if ans<target:break
        g.marks=orig
        return ans
    return calc
