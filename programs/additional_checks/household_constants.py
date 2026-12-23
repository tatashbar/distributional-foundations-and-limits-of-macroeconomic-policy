# Lemma 10 and Proposition 11: constants 2.338, .3418, 1.297, .004096 and the largest effect .093 (exact fractions, printed in decimals).
# The last two printed lines concern an earlier, smaller bound and Remark 2; no proof uses the first of them.
from fractions import Fraction as F
b,dl,D,r=F(98,100),F(8,10),F(4,100),F(12,35)
v=F(25,243); ln=2*(v+v**3/3)
mu=(F(1)/(1+D)+(1-r+F(36,100))/(F(8,10)+D)+r/(F(3,2)+D)+F(64,25)*ln)/3
mp=(1+(F(136,100)-r)/F(64,100)+r/(F(3,2)-b*D)**2+F(64,25)*(1/F('1.05')-1/(F('1.30')-b*D)))/3
Mp=b*(1+mp/(dl*mu*mu))
print('max M1',float(Mp),'length of {Delta>0} <=',float(Mp*D+D),'mass',float(F(64,25)*(Mp*D+D)),'r',float(r),F(64,25)*(Mp*D+D)<r)
print('t1<=',float(b*D+b/(dl*mu)),'D0',float(F(64,25)*D*D),F(64,25)*D*D,'dq cap',float(F(1,5)*b/F(6,5)*F(64,25)*D*D), 'bp cap',138.15675897180765*float(F(1,5)*b/F(6,5)*F(64,25)*D*D))
# proof that shipped .006 bound holds too
print(float(b*(F(1)/F('1.274')-1/(F('1.30')-F('.006')*b))-F('.006')*dl/F('.7608')**2))
# feasibility inputs of the triples: r/(1-2eta)<1 for 2eta<r
print(float(r/(1-r)))
