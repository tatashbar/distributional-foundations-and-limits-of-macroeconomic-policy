# Theorem 1: nominal and real yields, and upper bounds for V'' on the whole interval around each optimum (exact intervals).
# Adds to ../feedback.py, which it imports and runs; stops if V'' < 0 cannot be shown; the bounds themselves are printed in decimals.
"""Interval additions to feedback.py: reference yields, final yields, concavity on whole peak, date-zero range."""
import sys,io,contextlib;sys.path.insert(0,'.')
buf=io.StringIO()
with contextlib.redirect_stdout(buf):
    import feedback as fb
from feedback import *
from bounds import log as ilog
print(buf.getvalue().splitlines()[-3:])
fin={1:I('-202.076837194','-201.907992048'),0:I('216.309690475','216.309694052')}
for p in [1,0]:
    bb=(dw*(mu+1)-beta)/(beta*(1+dw)) if p else F(0)
    z=1+r*bb;t=t1/z;l,h=stagger(t)
    N=((z+t1/l)/F('.975')+(z+t1/h)/F('1.025'))/2
    i0=-ilog(beta*c*m*N);J=(1/l+1/h)/2
    real=-ilog(beta*c*m*J/f1)
    print('paired',p,'z0',z,'N',N,'i0 %',100*i0,'final %',100*i0+fin[p]/100,'real %',100*real)
    side=1-2*p;lo,hi=sorted([F('.017')*side,F('.023')*side])
    def conc(x,dep=0):
        d2=policy(x,p,False)[2].h
        if d2<0:return d2
        assert dep<12
        return max(conc(y,dep+1) for y in tiles(x.l,x.h,2))
    print('  max V\'\' on peak interval',float(max(conc(x) for x in tiles(lo,hi,12))))
    print('  slopes at 0',policy(F(0),p)[1])
    zz=[policy(x,p,False)[4] for x in tiles('-.05','.05',200)]
    print('  z range',float(min(v.l for v in zz)),float(max(v.h for v in zz)))
    print('  I at ends',policy(F('-.05'),p)[5],policy(F('.05'),p)[5])
