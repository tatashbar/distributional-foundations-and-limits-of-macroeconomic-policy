"""Floating point cross-check from actual totals, separate from interval code."""
from math import exp,log
k=.51*7/8*sum(w*e/(e-.33) for w,e in [(.25,.99),(.5,1),(.25,1.01)])
k0=.51*7/8/.67
def news(z,f):
    # Solve the early quote equation directly in nominal units.
    def roots(p):
        return [((.33**2+4*f*z*n/p)**.5-.33)/(2*f*z) for n in (.975,1.025)]
    l,h=.4,2.
    for _ in range(54):
        p=(l+h)/2
        if sum((z+.33/(f*v))*(1-v*v) for v in roots(p))>0:h=p
        else:l=p
    return roots(p)
def solve(x,j):
    t=max(0,min(1,(abs(x)-.005)/.03))
    s=.5-2*x-.004*(4*t*(1-t))**3
    f=x/2-x*x-.004*.03*(1 if x>0 else -1)*(16*t**4-38.4*t**5+32*t**6-64*t**7/7)
    F=.67*exp(-f); W=F/1.8
    G=.297/(exp(f)*(.8+(exp(-x)-.8)*s))
    U=log(W);Y=W+G;z=1
    for high in [0,1]:
        m=.08+high+(.75+.25*.67/F)*(high==j)
        b=max(0,(.8*m-.98)/(1.8*.98))
        Y+=.4*W*(m-.98*b)
        U+=.4*(log(W*(m-.98*b))+.8*log(1+b))
        z+=.4*b/1.8
    L=Y*(s*exp(f-x)+.8*(1-s)*exp(f))
    U=U/1.8-k0*L+.297*k0*log(G)
    Q=0
    f1=.51*7/8/k
    for v,n in zip(news(z,f1),(.975,1.025)):
        L=(.33+z*f1*v)*(v+1/v)/2
        U+=((.98+.8*.8)*log(f1*v/1.8)/1.8-.98*k*L)/2
        Q+=exp(-x)*(z+.33/(f1*v))/n/2
    return U,Q,G,Y
def limit(z,K=None):
    f=(7*.51+.92*1.3*.12)/(8*k)
    l,h=news(z,f)
    M=(.92+.08/.915)*(1/l+1/h)/(2*f)
    cash=.49*(.33+z*f*l)-.33
    if K is None:return .915*cash*M/(1-.98*f*l*.915*M)
    return .915*M*(cash+.98*f*l*K)
for j in (1,0):
    U,Q,G,Y=solve(0,j)
    z=1+2/9*max(0,(.8*(1.08+j)-.98)/1.764)
    X=1.24*(.92+.08/.915)*(.25/.66+.5/.67+.25/.68)
    cap=.98*.67*(limit(z,limit(1))-X)/Y
    peak=max(range(-500,501),key=lambda i:solve(i/10000,j)[0])
    l,h=(peak-1)/10000,(peak+1)/10000
    for _ in range(28):
        a,b=(2*l+h)/3,(l+2*h)/3
        if solve(a,j)[0]>solve(b,j)[0]:h=b
        else:l=a
    V,R,S,_=solve((l+h)/2,j)
    rate=1e4*log(Q/R)
    print('aligned' if j else 'crossed','GDP, capacity %, bp, spending, gain',round(Y,7),round(100*cap,5),round(rate,2),round(S,6),round(V-U,8))
    if j: assert -202.08<rate<-201.90 and .13414<cap<.13415
    else: assert 216.30<rate<216.32 and .10191<cap<.10192
print('PASS. Direct household accounts and nominal quote reconstruction.')
