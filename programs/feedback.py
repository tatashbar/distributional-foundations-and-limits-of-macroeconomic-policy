"""Two-date distributional transmission with reversion to a permanent reset.
All numerical inequalities use rational intervals. Derivatives are with respect
to t in quotes(), next population factor in continuation(), and x in policy().
"""
from core import *
from states import coeff,tiles,shortlog,exp
r=F(2,9);dw=F('.8');eta=F('.25');mu=F('1.08')
theta=F('1.3');K=sol(theta*d)[-1]
f1=phi();t1=g/f1
def quotes(t):
    for v,sign in [(F('.982'),1),(F('.988'),-1)]:
        assert (sign*(cond(t,v)+cond(t,upper(t,v)))).l>0
    l=I('.982','.988');h=upper(t,l)
    def w(z):return t*(1+1/(z*z))+2*z
    def b(z):return 1/z-z
    U=w(l);V=w(h);R=t+2*h;S=C*(t+2*l)
    def solve(e,j):
        return ((R*e-V*j)/(R*U+V*S),(S*e+U*j)/(R*U+V*S))
    lp,hp=solve(b(l)+b(h),C*l-h)
    def extra(z,v):return (2*t/z**3-2)*v*v-2*(1+1/z**2)*v
    lpp,hpp=solve(extra(l,lp)+extra(h,hp),2*(C*(lp+lp**2)-hp-hp**2))
    return (l,lp,lpp),(h,hp,hpp)
def continuation(z):
    t=t1/z
    a1=a2=N=Np=I(0)
    for (v,vt,vtt),news in zip(quotes(t),[F('.975'),F('1.025')]):
        vp=-vt*t/z;vpp=(vtt*t**2+2*vt*t)/z**2
        H=(v+1/v)/2;Hp=(1-1/v**2)*vp/2;Hpp=(1-1/v**2)*vpp/2+vp**2/v**3
        y=g+z*f1*v;yp=f1*(v+z*vp);ypp=f1*(2*vp+z*vpp)
        u=(beta+dw*F('.8'))/F('1.8')
        a1+=(u*vp/v-beta*k*(yp*H+y*Hp))/2
        a2+=(u*(vpp/v-(vp/v)**2)-beta*k*(ypp*H+2*yp*Hp+y*Hpp))/2
        N+=(z+t1/v)/news/2;Np+=(1-t1*vp/v**2)/news/2
    return a1,a2,Np/N
R=I('1.08','1.10')
L1,L2,NP=continuation(R)
print('future welfare first and second derivatives, log nominal moment slope',L1,L2,NP)
assert L1.h<0 and NP.l>0
def household(f,paired):
    cash=mu+paired+eta*(exp(f)-1)
    if paired:
        b=(dw*cash-beta)/(beta*(1+dw))
        b.inside('0','1')
        assert F('.65')*(1+b.h)<beta
        u=dw/(beta*(1+dw))
    else:
        assert (dw*cash).h<beta
        b=I(0);u=F(0)
    h=cash-beta*b
    q=1+2*r*(mu-1)+r*(h-mu-paired)
    return cash,b,h,q,1+r*b,u
def fiscal(paired):
    cash,b,h,q,Z,_=household(I(0),paired)
    Y=q*c+g
    fm=phi(theta*d);tm=g/(Z*fm)
    # Exact rational value at zero. Use exact input to stagger().
    bb=(dw*(mu+1)-beta)/(beta*(1+dw)) if paired else F(0)
    z=1+r*bb
    l,h=stagger(g/(z*fm));J=(1/l+1/h)/2
    slack=(1-a)*((T*z+beta*K)*l-(1-T)*g/fm)-d*(z*l+g/fm)
    assert slack.l>0
    U=a*m*J*((T*z+beta*K)*l-(1-T)*g/fm)
    H=beta*c*(U-X)
    print('paired',paired,'saving, q, z, GDP',b,q,Z,Y)
    print('normal slack, first issue, transfer, percent',slack,U,H,100*H/Y)
    assert K.l>X and U.l>X
    if paired:
        assert slack.l>F('.00488')
        (100*H/Y).inside('13.41481','13.41483')
    else:
        assert slack.l>F('.0115')
        (100*H/Y).inside('10.19154','10.19155')
    return Y,H
for t in tiles('.39','.58',19):
    (l,lp,_),(h,hp,_)=quotes(t)
    J=(1/l+1/h)/2;Jp=-(lp/l**2+hp/h**2)/2
    z=I(1,'1.10')
    der=a*m*(Jp*((T*z+beta*K)*l-(1-T)*z*t)+J*((T*z+beta*K)*lp-(1-T)*z))
    assert der.h<0
    # First base-year normalized resources at X rise in the demand factor.
    ordinary=(T*z+beta*X)*l-(1-T)*t1
    dz=J*(T*l-(T*z+beta*X)*lp*t/z)-Jp*t/z*ordinary
    assert dz.l>0
assert g/(F('1.10')*phi(3*d))>F('.39')
assert F('.333')/phi(-3*d,F('.01'))<F('.58')
assert (a*m*sol()[4]*((T+beta*X)*sol()[2]-(1-T)*t1)).l>X
Yp,Hp=fiscal(1);Yc,Hc=fiscal(0)
print('GDP % relative to paired, transfer pp and absolute',100*(Yc/Yp-1),100*(Hp/Yp-Hc/Yc),Hp-Hc)
assert Yc.l>Yp.h*F('1.01') and (Hp/Yp-Hc/Yc).l>F('.02') and (Hp-Hc).l>F('.02')
# Residual hours in S and reset M. Lower bounds on date zero checked in policy().
assert g+phi(-3*d,F('.01'))*F('.982')>2*r/k
assert (c*F('.97')+F('.30'))*F('.8')*F('.95')>2*r/k0
def policy(x,p,need=True):
    x=box(x)
    f,s,sp,Bx,Bp,Bpp,D,Dp,Dpp=coeff(x.l,x.h,F(1,2))
    cash,b,h,q,z,u=household(f,p)
    G=psi/(k0*D)
    cp=eta*exp(f)*s;cpp=eta*exp(f)*(sp+s*s)
    qp=r*(1-beta*u)*cp;qpp=r*(1-beta*u)*cpp
    zp=r*u*cp;zpp=r*u*cpp
    if p:
        z.inside('1.08','1.10')
        assert zp.l>0 and (1-NP*zp).l>F('.98')
    q.inside('.94','1.05')
    assert ((q*c+F('.30')*exp(f))*Bx).l>2*r*(mu-F('.5'))/k0
    assert ((T*q+beta*X)*c/exp(f)-(1-T)*F('.36')-B).l>0
    # Worker envelope derivative is 1/h. Remove constants and center future term.
    _,b0,h0,q0,z0,_=household(I(0),p)
    V=None
    if need:
        V=-(1+psi)*f-k0*c*(q*Bx-q0*F('.9'))+psi*shortlog(F('.9')/Bx)
        V+=r*(shortlog(h/h0)+dw*shortlog((1+b)/(1+b0)))+L1*(z-z0)
    d1=-(1+psi)*s-k0*c*(q*Bp+qp*Bx)-psi*Bp/Bx+r*cp/h+L1*zp
    d2=-(1+psi)*sp-k0*c*(q*Bpp+2*qp*Bp+qpp*Bx)-psi*(Bpp/Bx-(Bp/Bx)**2)
    d2+=r*(cpp/h-(1-beta*u)*(cp/h)**2)+L1*zpp+L2*zp**2
    return V,d1,d2,G,z, x-NP*(z-z0)
for p in [1,0]:
    side=1-2*p
    lo,hi=sorted([F('.017')*side,F('.023')*side])
    ref=policy(side*F('.02' if p else '.0216'),p)[0].l
    def exclude(x,depth=0):
        _,s2,cc,G,*_=policy(x,p,False)
        G.inside('.30','.36')
        if x.l>=lo and x.h<=hi:
            if cc.h<0:return
        else:
            top=policy((x.l+x.h)/2,p)[0].h+max(abs(s2.l),abs(s2.h))*(x.h-x.l)/2
            if top<ref:return
        assert depth<10,str(x)
        for v in tiles(x.l,x.h,2):exclude(v,depth+1)
    for x in tiles('-.05','.05',200):exclude(x)
    assert policy(lo,p)[1].l>0 and policy(hi,p)[1].h<0
    for sign in [1,-1]:
        l,h=lo,hi
        for _ in range(24):
            v=(l+h)/2;slope=policy(v,p,False)[1]
            if (slope.l if sign==1 else slope.h)>0:l=v
            else:h=v
        if sign==1:low=l
        else:high=h
    assert policy(low,p)[1].l>0 and policy(high,p)[1].h<0
    xx=I(low,high);V,_,_,G,z,rate=policy(xx,p)
    print('paired',p,'relative price bp, nominal bp, G %, next z, gain',xx*10000,rate*10000,G*100,z,V)
    assert (rate*side).l>F('.018') and (side*(G-g)).l>0
    if p:
        (rate*10000).inside('-202.08','-201.90')
        G.inside('.32682','.32684')
    else:
        (rate*10000).inside('216.30','216.32')
        G.inside('.33370','.33371')
(100*(Yc/Yp-1)).inside('5.8493','5.8494')
(100*(Hp/Yp-Hc/Yc)).inside('3.2232','3.2233')
print('PASS. Pairing alone reverses both instruments with forward feedback.')
