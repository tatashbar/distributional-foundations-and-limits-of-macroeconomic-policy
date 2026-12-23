"""All public M cells. Structural weights combine shares before exponentiation."""
from policy_bounds import *
from functools import lru_cache
@lru_cache(None)
def coeff(lo,hi,w):
    # The two bumps do not overlap. Split at zero before calling.
    assert lo>=0 or hi<=0
    side=1 if lo>=0 else -1
    return pieces(I(lo,hi),side,amp*(w if side==1 else 1-w))
def profile(x,w,q):
    x=box(x)
    f,s,sp,b,bp,bpp,D,Dp,Dpp=coeff(x.l,x.h,w)
    v=-(1+psi)*f-k0*c*q*(b-base)+psi*shortlog(base/b)
    slope=-(1+psi)*s-(k0*c*q+psi/b)*bp
    curv=-(1+psi)*sp-(k0*c*q+psi/b)*bpp+psi*(bp/b)**2
    return v,slope,curv,psi/(k0*D),bp
def cutoff(x,w,q,ref,depth=0):
    v=profile((x.l+x.h)/2,w,q)[0];s=profile(x,w,q)[1]
    if v.h+max(abs(s.l),abs(s.h))*(x.h-x.l)/2<ref:return
    assert depth<10
    for y in tiles(x.l,x.h,2):cutoff(y,w,q,ref,depth+1)
def isolate(w,q,l,h):
    for _ in range(34):
        m=(l+h)/2;s=profile(m,w,q)[1]
        if s.l>0:l=m
        else:assert s.h<0;h=m
    return I(l,h)*10000
if __name__=='__main__':
    Q=I(1,F(76,75))
    for w in [F(1),F(0),F(4,17)]:
        side=1 if w==1 else -1
        l,h=sorted([side*F('.017'),side*F('.023')])
        assert profile(l,w,Q)[1].l>0 and profile(h,w,Q)[1].h<0
        for x in tiles(l,h,60):
            _,_,cc,G,bp=profile(x,w,Q)
            assert cc.h<-7 and bp.h<0 and (side*(G-g)).l>0
        for q in [F(1),F(76,75)]:
            ref=profile(side*F('.02'),w,q)[0].l
            for x in tiles('-.05','.05',200):
                profile(x,w,q)[3].inside('.30','.36')
                if not (l<=x.l and x.h<=h):cutoff(x,w,q,ref)
            print('structural weight',w,'q',q,'optimal bp',isolate(w,q,l,h))
        if w!=F(4,17):
            i,j=[isolate(w,F(q),l,h) for q in ['1.00773994','1.00792810']]
            print('illustrative change for rounded inputs in bp',j-i)
    print('PASS. Diagonal reversal, two off-diagonal cuts and strict slopes.')
