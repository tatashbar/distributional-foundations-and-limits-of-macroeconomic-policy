"""Rational checks for the heterogeneous-agent extension. No quadrature or wealth grid."""
from core import *
D=F('.04');lam=F('.2');A=1+lam;dw=F('.8')
lo=F('.8');hi=F('1.5');mu=F('1.04')
ratio=(mu-lo)/(hi-lo);share=F('.64')
assert ratio==F(12,35)
assert share*F('1.175')+(1-share)*lo==mu
# Bounds on all households' Euler thresholds, including zero inherited saving
m0=1/mu
m1=(1-ratio)/(lo-beta*D)+ratio/(hi-beta*D)
t0=beta/(dw*m1);t1=beta/(dw*m0)
assert F('1.115')<t0<=t1==F('1.274')
assert 1+D<t0 and t0-D>F('1.05') and t1<F('1.30')
assert dw/(D+mu)>beta/(hi-beta*D)
print('cash threshold bounds',I(t0,t1),'upper corner margin',I(dw/(D+mu)-beta/(hi-beta*D)))
qmax=(1+lam*(mu+D))/A
assert qmax==F(76,75) and mu-beta*D>1
assert g/phi(3*d)/qmax>F('.44')
print('q range',I(1,qmax))
# M curve has same spending targets in neighboring economies and covers the small menu
from nonlinear import exp
for x in [F('-.005'),F('.005')]:
    G=exp(-x/2+x*x)*((c*I(1,qmax)+g)*(exp(x)-1)+g)
    print('curve G',G)
    if x<0:G.inside('.325','.326')
    else:G.inside('.334','.335')
# Lower bounds for the residual owner's hours in each regime, divided by scale.
# In M aggregate unit labor >= .8*exp(-.04) under flexibility or observed decisions.
assert F('.8')*exp(F('-.05')).l*(c*F('.96')+F('.30'))>lam*mu/(A*k0)
assert g>lam*mu/(A*k)
# The government's low-news cash is increasing in q. Late wage ratio f is fixed.
# Multiply through by 1/(u f). Worst continuation normalized Z=X or K.
def deriv(t,l,h):
    def w(z):return t*(1+1/(z*z))+2*z
    def b(z):return 1/z-z
    U=w(l);V=w(h);R=t+2*h;S=C*(t+2*l)
    lp=(R*(b(l)+b(h))-V*(C*l-h))/(R*U+V*S)
    hp=(S*(b(l)+b(h))+U*(C*l-h))/(R*U+V*S)
    J=(1/l+1/h)/2
    Jp=-(lp/(l*l)+hp/(h*h))/2
    return lp,J,Jp
least=1
for n in range(44,58):
    t=I(F(n,100),F(n+1,100))
    for z,sgn in [(F('.982'),1),(F('.988'),-1)]:
        assert (sgn*(cond(t,z)+cond(t,upper(t,z)))).l>0
    L=I('.982','.988');H=upper(t,L)
    lp,J,Jp=deriv(t,L,H)
    tax=I('.364','.626');q=I(1,qmax);Z=I(X,sol(3*d)[-1].h);u=I(a,1)
    slope=tax*L-(tax*q+beta*Z)*lp*t/q-Z*Jp*t/(u*m*J*J*q)
    least=min(least,slope.l)
assert least>F('.30')
print('S cash derivative after division by u*f, lower bound',I(least))
# With a fixed rate change and fixed purchases, output responds to q.
# the M receipt identity has positive scale derivative at fixed z, G.
print('PASS. Income distribution, saving constraints and fiscal transport.')
from policy_bounds import pieces,mix,amp,tiles
# Joint policy as a function of the distribution statistic q.
def shape(x,side,q,value):
    p=int(side>0)
    v,s,h,G=mix(x,p,amp,value)
    _,_,_,B,Bp,Bpp,*_=pieces(x,side,amp)
    r=k0*c*(q-1)
    return v-r*(B-F('.9')) if value else None,s-r*Bp,h-r*Bpp,G,Bp,Bpp
for side in [1,-1]:
    left,right=sorted([F('.017')*side,F('.023')*side])
    qs=I(1,qmax)
    assert shape(left,side,qs,False)[1].l>0 and shape(right,side,qs,False)[1].h<0
    for x in tiles(left,right,60):
        v,s,h,G,Bp,Bpp=shape(x,side,qs,False)
        assert h.h<-12
    for q in [F(1),qmax]:
        ref=shape(F('.02')*side,side,q,True)[0].l
        for x in tiles('-.05','.05',200):
            if left<=x.l and x.h<=right:continue
            mid=(x.l+x.h)/2
            cap=shape(mid,side,q,True)[0].h
            slope=shape(x,side,q,False)[1]
            assert cap+(x.h-x.l)*max(abs(slope.l),abs(slope.h))/2<ref
    l,r=sorted([v*side for v in ([F('.0198'),F('.0203')] if side==1 else [F('.0192'),F('.0198')])])
    assert shape(l,side,qs,False)[1].l>0 and shape(r,side,qs,False)[1].h<0
    for x in tiles(l,r,40):
        v,s,h,G,Bp,Bpp=shape(x,side,qs,False)
        assert Bp.h<0 and (side*(G-g)).l>0
    print('HANK side',side,'joint bp range',I(l,r)*10000)
print('PASS. Rate optimum responds strictly to aggregate saving.')
# The fixed assignment e0 uses the full continuous component against the atom.
test=F('.006')
slack=beta*(1/t1-1/(F('1.30')-beta*test))-dw*test/(lo-beta*D)**2
assert slack>F('.003')
pol=F('.5625')
assert pol*share==1-share and 1+F('.09')<t0
assert ratio-F('.25')>=0 and ratio+F('.25')<=1
gap=2*F('.25')*share*pol/F('.25')*D*test
deltaq=lam*beta*gap/A
print('Euler score floor, matched-history saving difference, demand-factor difference, GDP difference',I(slack),I(gap),I(deltaq),I(c*deltaq))
assert c*deltaq>F('.0000189')
print('PASS. Identical marginals can change demand.')
