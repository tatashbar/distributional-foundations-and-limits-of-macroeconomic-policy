# Corollary 2: enclosure of dx*/dq on the intervals around both optima, for q in [1, 76/75] (exact intervals).
# Prints the slope, the effect of the kernel e_0 and the largest effect of any pairing with slope range and gap bound, in basis points.
"""Certified enclosure of dx*/dq (bp per unit q) on the peak brackets, whole q range."""
from policy_bounds import *
dq=F('.00018816')
for side,lo_,hi_ in [(1,'.0198','.0203'),(-1,'-.0198','-.0192')]:
    out=[]
    for qa,qb in [(F(1)+F(i,75*8),F(1)+F(i+1,75*8)) for i in range(8)]:
        q=I(qa,qb); r=k0*c*(q-1)
        for x in tiles(lo_,hi_,40):
            _,s,h,G=mix(x,int(side>0),amp,False)
            _,_,_,B,Bp,Bpp,*_=pieces(x,side,amp)
            sc=s-r*Bp
            if sc.l>0 or sc.h<0: continue
            out.append(k0*c*Bp/(h-r*Bpp))
    L,H=min(o.l for o in out),max(o.h for o in out)
    print('side',side,'slope bp per q',float(L*10000),float(H*10000),'n=0 effect bp',float(L*10000*dq),float(H*10000*dq),'cap r*D0 bp',float(H*10000*F('.2')*beta/F('1.2')*F(12,35)*F('.04')))
