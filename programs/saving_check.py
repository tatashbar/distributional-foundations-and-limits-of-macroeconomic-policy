"""Numerical illustration only. Uses the endogenous grid method, no project imports.
Euler bounds in distribution.py and the analytical proof do not rely on this grid.
"""
from bisect import bisect_right
from math import exp,log

def solve(n):
    beta=.98;delta=.8;D=.04;r=12/35
    grid=[D*i/n for i in range(n+1)]
    # Continuation density is exactly uniform over a segment plus three atoms.
    # Piecewise-linear consumption allows exact integration of its reciprocal.
    points=[1.12+a*2 for a in grid]
    def rule(x):
        if x<=points[0]:return 0
        if x>=points[-1]:return D
        j=bisect_right(points,x)-1
        return grid[j]+(grid[j+1]-grid[j])*(x-points[j])/(points[j+1]-points[j])
    def consume(x):return x-beta*rule(x)
    def integral(a,b):
        knots=[a]+points[bisect_right(points,a):bisect_right(points,b)]+[b]
        ret=0
        for l,h in zip(knots,knots[1:]):
            cl=consume(l);ch=consume(h)
            ret+=(h-l)*(log(ch/cl)/(ch-cl) if abs(ch-cl)>1e-13 else 1/cl)
        return ret
    def mu(b):
        return (1/consume(1+b)+(1-r+.36)/consume(.8+b)+r/consume(1.5+b)+.64*integral(1.05+b,1.30+b)/.25)/3
    for _ in range(100):
        new=[beta*b+beta/(delta*mu(b)) for b in grid]
        err=max(abs(a-b) for a,b in zip(new,points))
        points=new
        if err<1e-10:break
    assert err<1e-10 and points[0]>1.1152 and points[0]<1.274
    def average(b):
        knots=[1.05+b]+[x for x in points if 1.05+b<x<1.30+b]+[1.30+b]
        return sum((h-l)*(rule(h)+rule(l))/2 for l,h in zip(knots,knots[1:]))/.25
    qs=[]
    for sign in [1,-1]:
        p=r+sign*.5625/4
        saving=.64*(p*average(D)+(1-p)*average(0))
        qs.append((1+.2*(1.04+D*r-beta*saving))/1.2)
    assert .67*(qs[1]-qs[0])>.0000189
    print('household illustration, intervals',n,'threshold',round(points[0],7),'demand factors',*[round(q,8) for q in qs],'GDP difference',round(.67*(qs[1]-qs[0]),8))
    return qs
a=solve(24);b=solve(96)
assert max(abs(x-y) for x,y in zip(a,b))<1e-6
print('PASS. Numerical household illustration, no continuum inference.')
