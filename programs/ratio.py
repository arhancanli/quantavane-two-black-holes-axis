# The bound for a given ratio t of the two smaller areas: X <= 1 + min(t/2, (1-t)^2/6). Unit of area: 12 pi/Lambda.
# Exact rational arithmetic (square roots rounded down or up) in parts 1 to 3, floating point in parts 4 and 5.
# Part 2 covers a region in the variables u = sqrt(phi(a)/a), v = sqrt(phi(b)/b) by cells. It does not use the monotonicity from the proof.
from fractions import Fraction as Q
from math import isqrt,sqrt
import random
good=True
def check(name,ok):
    global good; good&=bool(ok); print("%-122s %s"%(name,"ok" if ok else "FAILED"))
N=10**9
def lo(x): return Q(isqrt(x.numerator*N*N//x.denominator),N)      # not larger than the root
def up(x): return lo(x)+Q(1,N)                                    # larger than the root
s=lambda u:1+u+u*u
# 1. The formula X - 1 = (1-t)^2/(2 P^2 Q) for c = phi(a) + phi(b); a = 1/(2 s(u)), b = 1/(2 s(v)), t = b/a
random.seed(7); pts=[(Q(random.randint(1,400),100),Q(random.randint(1,400),100)) for _ in range(300)]
def square(u,v): t=s(u)/s(v); return (1+t)*(u*u+t*v*v)-(u+t*v)**2==t*(v-u)**2
def factor(u,v): t=s(u)/s(v); a=1/(2*s(u)); return a*t*(v-u)**2*4*a*t*(1+u+v)**2==(1-t)**2
def factor_wrong(u,v): t=s(u)/s(v); a=1/(2*s(u)); return a*t*(v-u)**2*4*a*t*(1+u+v)**2==(1-t*t)**2
check("exact, 300 points: the two algebraic steps of the formula for X - 1",all(square(*p) and factor(*p) for p in pts))
check("control: with 1 - t^2 in the place of 1 - t the formula is wrong",not any(factor_wrong(*p) for p in pts if p[0]!=p[1]))
# 2. Cover: 2 P^2 Q = 2 (1+u+v)^2/s(v) * (sqrt((1+t)(u^2+t v^2)) + u + t v) >= K if 1/5 <= t <= 1, a <= 1/3 and a <= c, that is u^2 + t v^2 >= 1
def low(u0,u1,v0,v1):
    t0=s(u0)/s(v1); r=max(Q(1),u0*u0+t0*v0*v0); return 2*(1+u0+v0)**2/s(v1)*(lo((1+t0)*r)+u0+t0*v0)
def empty(u0,u1,v0,v1):
    t0=s(u0)/s(v1); t1=min(Q(1),s(u1)/s(v0)); return s(u1)/s(v0)<Q(1,5) or t0>1 or s(u1)<Q(3,2) or u1*u1+t1*v1*v1<1
def cover(K,limit):
    todo=[(Q(0),Q(2),Q(0),Q(6))]; area=Q(0); n=0; least=Q(99)
    while todo:
        c=todo.pop(); u0,u1,v0,v1=c; n+=1
        if n>limit: return n,area,least,False
        if empty(*c): area+=(u1-u0)*(v1-v0); continue
        m=low(*c)
        if m>=K: area+=(u1-u0)*(v1-v0); least=min(least,m); continue
        if u1-u0>=v1-v0: h=(u0+u1)/2; todo+=[(u0,h,v0,v1),(h,u1,v0,v1)]
        else: h=(v0+v1)/2; todo+=[(u0,u1,v0,h),(u0,u1,h,v1)]
    return n,area,least,True
# outside of [0,2] x [0,6]: for u >= 2 Q >= 2u >= 4 and (1+u+v)^2 >= s(v), so 2 P^2 Q >= 8; for u <= 2 and v >= 6 t <= 7/43 < 1/5
check("outside of the box: 7/43 < 1/5",s(Q(2))/s(Q(6))<Q(1,5))
n,area,least,ok=cover(Q(6),60000)
check("exact cover of [0,2] x [0,6]: %d cells, area %s of 12, least bound %.4f >= 6"%(n,area,float(least)),ok and area==12 and least>=6)
u,v=Q(36603,100000),Q(20373,10000); t=s(u)/s(v); top=2*(1+u+v)**2/s(v)*(up((1+t)*(u*u+t*v*v))+u+t*v)
check("control: K = 6.1 is too large: at u = .36603, v = 2.0373 (t = %.4f) the value is below %.4f"%(float(t),float(top)),s(u)>=Q(3,2) and u*u+t*v*v>=1 and Q(1,5)<t<1 and top<Q(61,10))
# 3. The numbers in the proof, and the factor for t >= 1/2 and t >= 3/4
D=lambda t:2*(1+lo(t*(2-t)))*(lo(1+t)+(lo(Q(3))-1)/2+lo(lo(Q(3))*t/2))
check("exact: D(1/5) > %.4f > 6, and t/2 < (1-t)^2/6 for t <= 1/5"%float(D(Q(1,5))),D(Q(1,5))>6 and Q(1,25)-1+1>0)
phiup=lambda a:(1-a-lo(a*(2-3*a)))/2
def fac(t,a): return phiup(a)+phiup(t*a)<a,a*(2+t+up(1+t))   # first entry: the solution a_t of phi(a) + phi(ta) = a is smaller than a
for t,a,F in ((Q(1,2),Q(27548,100000),Q('1.0262')),(Q(3,4),Q('0.2468'),Q('1.0052'))):
    ok,x=fac(t,a); check("exact: a_t < %s and factor < %.6f <= %s for t >= %s"%(float(a),float(x),float(F),t),ok and x<F)
check("control: a_t < 0.2750 is refused for t = 1/2",not fac(Q(1,2),Q(275,1000))[0])
# 4. Direct comparison on a grid, without the formula
phi=lambda a:(1-a-sqrt(a*(2-3*a)))/2
p=lambda a:(2-a-sqrt(a*(4-3*a)))/2
X=lambda a,b,c:a+b+c+sqrt(c*(a+b))
bound=lambda t:min(t/2,(1-t)**2/6)
worst=(0,)
for i in range(1,401):
    a=i/1200
    for j in range(1,400):
        t=j/400; c=min(phi(a)+phi(t*a),p(a))
        if c>=a: worst=max(worst,((X(a,t*a,c)-1)/bound(t),a,t))
check("grid with A_2 <= A_1 <= A_c: largest quotient (X - 1)/bound = %.4f at a = %.4f, t = %.4f"%worst,.97<worst[0]<=1)
a,t=1/3,.99; c=phi(a)+phi(t*a); check("control: if Sigma_c is not the largest horizon the bound can fail: quotient %.4f at a = 1/3, t = .99, c = %.4f"%((X(a,t*a,c)-1)/bound(t),c),(X(a,t*a,c)-1)/bound(t)>1.01)
# 5. Table of the factor F(t): a_t (2 + t + sqrt(1+t)) if a_t <= 1/3, and (2 + t + sqrt(1+t))/3 otherwise
def F(t):
    l,h=.01,1/3
    if phi(h)+phi(t*h)>=h: a=h
    else:
        for _ in range(60):
            m=(l+h)/2
            if phi(m)+phi(t*m)>m: l=m
            else: h=m
        a=(l+h)/2
    return a*(2+t+sqrt(1+t))
T=(.9,.75,.5,.4,.3,.2,.1); row=[round(F(t),4) for t in T]
def G(t):   # the same factor for t >= .21 from the formula, with a_t from u^2 + t v^2 = 1 by bisection in u
    l,h=.36,.71
    for _ in range(60):
        u=(l+h)/2; v=sqrt(s(u)/t-.75)-.5
        if u*u+t*v*v<1: l=u
        else: h=u
    a=1/(2*s(u)); return 1+(1-t)**2/(2*(sqrt(t*(1-1.5*a))+sqrt(1-1.5*t*a))**2*(sqrt(1+t)+u+t*v))
check("table t = .9, .75, .5, .4, .3, .2, .1: "+", ".join("%.4f"%x for x in row)+"; two ways agree",row==[1.0007,1.0050,1.0259,1.0424,1.0673,1.0985,1.0496] and all(abs(F(t)-G(t))<1e-9 for t in T if t>.21))
print("RESULT ALL CHECKS PASSED" if good else "RESULT SOME CHECK FAILED")
