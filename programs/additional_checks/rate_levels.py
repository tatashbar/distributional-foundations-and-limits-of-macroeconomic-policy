# Proposition 12: asserts .996, [.6637, .6700], [1.274, 1.287] and 4.58 with exact intervals.
# Imports ../core.py and ../large_news.py, which prints its own output first; stops if a bound fails.
from core import *
from large_news import slope as sl
f=phi(); lam,A,D=F('.2'),F('1.2'),F('.04')
# derivative bound .996 on the whole certified range
for n in range(440,580,5):
    t=I(F(n,1000),F(n+5,1000)); l=I('.982','.988'); u=upper(t,l); *_,lp,hp=sl(t,l,u)
    assert min((1+t*t*lp/(l*l)).l,(1+t*t*hp/(u*u)).l)>=F('.996')
qtop=1+lam*D/A          # largest next-year factor in state N
assert g/f<F('.4927') and g/f/qtop>F('.489')
Lo,Hi=F(9),F(0); N=16
for i in range(N):
    q=I(1+(qtop-1)*i/N,1+(qtop-1)*(i+1)/N); t=g/f/q
    lo,hi=F('.982'),F('.988')
    for _ in range(60):
        x=lo+(hi-lo)/8
        if (cond(t,x)+cond(t,upper(t,x))).l>0: lo=x
        x=hi-(hi-lo)/8
        if (cond(t,x)+cond(t,upper(t,x))).h<0: hi=x
    l=I(lo,hi);u=upper(t,l);*_,lp,hp=sl(t,l,u)
    S=((q+g/(f*l))/F('.975')+(q+g/(f*u))/F('1.025'))/2
    d=((1+t*t*lp/(l*l))/F('.975')+(1+t*t*hp/(u*u))/F('1.025'))/2/S
    Lo=min(Lo,d.l);Hi=max(Hi,d.h)
assert F('.6637')<=Lo<=Hi<=F('.6700')
d1=lam/A*F(18,15625); d2=lam/A*F('.004096')
assert d1*F('.6637')>=F('.0001274') and d1*F('.6700')<=F('.0001287') and d2*F('.6700')<=F('.000458')
print('PROP12 PASS',float(Lo),float(Hi),float(d1*Lo*10**4),float(d1*Hi*10**4),float(d2*Hi*10**4))
