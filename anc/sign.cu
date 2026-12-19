// Bound the Fourier samples by exact signed-integer dot products.
// q holds the grid vertices. The trigonometric table is scaled by a power of two.
extern "C" __global__ void sample(const int *q,const int *freq,const long long *a,const int *L,
  const double *scales,double2 *out,int nv,int nm,int nh,int period,int r){
  int i=blockIdx.x*blockDim.x+threadIdx.x,h=blockIdx.y;
  if(i>=nv)return;
  long long sum=0;
  for(int j=0;j<nm;j++){
    int x=0;
    #pragma unroll
    for(int u=0;u<4;u++) if(u<r)x+=freq[j*r+u]*q[u*nv+i];
    sum+=a[h*nm+j]*L[(x%period+period)%period];
  }
  const double *p=scales+h*4;
  double lo=__ll2double_rd(sum),hi=__ll2double_ru(sum);
  out[h*nv+i]=make_double2(__dadd_rd(__dmul_rd(lo,lo<0?p[1]:p[0]),-p[2]),
                            __dadd_ru(__dmul_ru(hi,hi>0?p[1]:p[0]),p[2]));
}
extern "C" __global__ void mix(const double2 *data,const double *a,double2 *out,int n,int d){
  int i=blockIdx.x*blockDim.x+threadIdx.x;
  if(i>=n)return;
  double lo=0.,hi=0.;
  for(int j=0;j<d;j++){
    double2 x=data[j*n+i]; double l=a[j],u=a[j+d];
    lo=__dadd_rd(lo,fmin(__dmul_rd(l,l<0?x.y:x.x),__dmul_rd(u,u<0?x.y:x.x)));
    hi=__dadd_ru(hi,fmax(__dmul_ru(l,l<0?x.x:x.y),__dmul_ru(u,u<0?x.x:x.y)));
  }
  out[i]=make_double2(lo,hi);
}
// Each derivative step applies -eta*d^2/dtheta_i^2, a multiplier of +eta*k_i^2.
// Propagate the corner maxima back through these steps to the value.
extern "C" __global__ void certify(const double2 *s,const int *corners,const int *next,int *mark,
                 int nc,int nv,int r,int nh,int low,double tail){
  int i=blockIdx.x*blockDim.x+threadIdx.x;
  if(i>=nc)return;
  int v[16];
  for(int k=0;k<(1<<r);k++)v[k]=corners[k*nc+i];
  double A[36];
  int j=v[0], sign=s[j].x>tail?1:(s[j].y< -tail?-1:0);
  if(!sign){mark[i]=0;return;}
  double cap=-1e300;
  for(int k=0;k<(1<<r);k++){
    double2 t=s[v[k]];
    cap=fmax(cap,sign>0?-t.x:t.y);
  }
  if(cap>=-tail){mark[i]=0;return;}
  for(int h=nh-1;h>=0;h--){
    double l=cap;
    if(h){
      l=-1e300;
      for(int k=0;k<(1<<r);k++){
        double2 t=s[v[k]+h*nv];
        l=fmax(l,sign>0?-t.x:t.y);
      }
    }
    if(h<low)for(int k=0;k<r;k++)l=__dadd_ru(l,fmax(0.,A[next[h*r+k]]));
    A[h]=l;
  }
  mark[i]=A[0]< -tail?sign:0;
}
__device__ int root(int *p,int i){
  int k;
  while((k=atomicAdd(p+i,0))!=i)i=k;
  return i;
}
// Code 0 joins equal signs incl. the complement; +/-1 joins all except the opposite sign.
extern "C" __global__ void linkgrid(const int *nbr,const int *mark,int *p,int n,int r,int code){
  int i=blockIdx.x*blockDim.x+threadIdx.x;
  if(i>=n || (code && mark[i]==-code))return;
  for(int a=0;a<r;a++){
    int j=nbr[a*n+i];
    if(j<0 || (code?mark[j]==-code:mark[j]!=mark[i]))continue;
    int u=i,v=j;
    while(true){
      u=root(p,u);v=root(p,v);
      if(u==v)break;
      int top=max(u,v),bot=min(u,v);
      int k=atomicCAS(p+top,top,bot);
      if(k==top)break;
      u=k;v=bot;
    }
  }
}
extern "C" __global__ void volumes(const int *p,const int *mark,const int *wt,const int *flag,
             int *vol,int *face,int *visible,int n,int code){
  int i=blockIdx.x*blockDim.x+threadIdx.x;
  if(i>=n || (code && mark[i]==-code))return;
  int j=i;
  while(p[j]!=j)j=p[j];
  atomicAdd(vol+j,wt[i]);
  if(flag[i])atomicOr(face+j,flag[i]);
  if(mark[i])atomicExch(visible+j,mark[i]);
}
