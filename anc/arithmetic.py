from roots import *
import sympy as sp
def mixed():
    x=sp.symbols('x:3'); a,b,c=x
    v=[1,2*a-1]
    for i in range(3):v.append(sp.expand(2*a*v[-1]-v[-2]))
    v=list(map(sp.sympify,v))
    def det(k):return sp.Matrix([[v[j].subs(a,y) for j in k] for y in x]).det()
    p=sum(x);q=a*b+a*c+b*c;r=a*b*c
    for inds,P in [((0,2,3),4*q-2*p+3),((1,2,3),8*r-4*q+4*p-3),((0,1,4),4*p*p-4*q-2*p-3)]:
        assert sp.expand(P*det((0,1,2))-det(inds))==0
    print('H3 determinant division checked')
    from flint import arb_mat
    for n in (101,125):
        A=[x for x in combinations(range(12),3) if sq(x)==n]
        assert len(A)==4
        def val(w,j):
            a,b=[i for i in w if not i%2];k=sum(w)-a-b
            f=lambda v:(arb(v*j)/24).cos_pi()
            return f(k)*((-1)**(b//2)*f(a)-(-1)**(a//2)*f(b))
        if n==101:
            M=arb_mat([[val(x,j) for j in range(1,5)] for x in A]);assert abs(M.det())>0
        else:
            M=arb_mat([[val(x,j) for j in (2,4,6,7,9)] for x in A]+[[1]*5])
            assert abs(M.det())>0
            z=M.solve(arb_mat([[0],[0],[0],[0],[1]]))
            for i,w in enumerate((103,245,299,20,334)):
                assert z[i,0]>0 and abs(1000*z[i,0]-w)<1
            before=[sq(x) for x in combinations(range(12),3) if sq(x)<125]
            index=1+len(before)
            sector=1+sum(e%2 for e in before)
            assert (index,sector,2*sector-2)==(109,55,108)
            print('E3 125 fixed-line upper bound',2*sector-2,'first index',index)
            print('125 barycentric weights',[float(z[i,0]) for i in range(5)])
def cube():
    n=1;last=[None,None]
    for N in range(401):
        a=sum(sq(x)==N for x in product(range(isqrt(N)+1),repeat=3))
        x=arb(N).sqrt()
        m=isqrt(N)
        R=3*x**3/(4*pi)
        F=6*(pi*N/4+1)
        L=12*(m-1)
        if N>=2 and a:
            for j,b in enumerate((R+F/2+3*L/4+7,4*R/3+F/3+2*L/3+arb(20)/3)):
                assert b<n or b>=n
                if b>=n:last[j]=(N,n)
        if N==50:
            assert R-F/2-L/4-1<0<R-L/4-1
            assert 4*R/3+F/3+2*L/3+arb(20)/3>240
        n+=a
    print('cube last',last)
    assert last==[(65,345),(50,240)]
    z=arb(125).sqrt()
    assert (pi/6-1/pi)*z>pi/2+8/z
    z=arb(400).sqrt()
    assert (pi/6-3/(4*pi))*z>3*pi/4+9/z
def tails():
    for j in range(3):
        y=[24,40,40][j]
        rho=[(arb(35)/4).sqrt(),arb(6).sqrt(),arb(3).sqrt()][j]
        f=(pi/36-1/(8*pi))*y-pi*rho/12
        if j==2:v=pi*arb(2).sqrt()/4+arb(5)/4*(1+arb(2).sqrt()+arb(3).sqrt())/y+arb(3)/y**2
        else:v=(pi/8+arb(1)/y+arb(3)/(2*y*y))/(2 if j==0 else 1)
        assert f>v

from math import comb
def prove(h,n):
    # s=x^2+y^2; z is measured from the ball centre
    @cache
    def integ(i,j):
        return sum(Q((-1)**l*comb(i+1,l),2*l+j+1)*(1-(-h)**(2*l+j+1)) for l in range(i+2))/(i+1)
    def pair(u,v):
        C=K=Q(0)
        for (i,j),a in u.items():
            for (k,l),b in v.items():
                C+=a*b*integ(i+k,j+l)
                if i*k:K+=a*b*4*i*k*integ(i+k-1,j+l)
                if j*l:K+=a*b*j*l*integ(i+k,j+l-2)
        return C,K
    polys=[{(i,j):1,(i+1,j):-1,(i,j+2):-1} for i in range(n//2+1) for j in range(n-2*i+1)]
    coeff=[-20790575372, 14660759654, -8907161136, 34955251585, 21449156849, -222880837343, -130469718756, 938957752748, -28850232900, -1570457970786, 556664772241, 948870219065, -540923325298, 12577790445, 1773003972, 13599082778, -312642183826, -166990643916, 2745518418493, -408343464483, -7866231823055, 3815527427555, 7075869212759, -4902153686281, -2209551945, -31372386842, 6509186365, 857411911161, -392170737090, -5644129251507, 3898781987725, 10117863989327, -8969228033240, 361970658, 19680455747, -34672139516, -520051102029, 718225353971, 2557257008828, -3665405869898, -64468692, 1315184435, 13942347346, -106614383749, 129312609977, -364742789, 3502621260, -5359695603, 67598147]
    assert len(coeff)==len(polys)
    P=Counter()
    for q,a in zip(polys,coeff):
        for k,v in q.items():P[k]+=a*v
    norm,en=pair(P,P)
    scale2=ball(en/norm)/pi**2
    area_over_pi=scale2*ball(1-h*h)
    if h==Q(1,2) and n==12:
        assert 0<area_over_pi<arb('0.595659')
    ratio=(arb(4)/3-scale2**arb('1.5')*ball(integ(0,0)))/area_over_pi
    print(h,n,ratio,area_over_pi)
    return ratio,coeff

def arithmetic():
    mixed()
    tails()
    cube()
    value,_=prove(Q(1,2),12)
    assert value>arb('0.9016')
    print('Contact calculation passed')
if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable assertions')
    arithmetic()
