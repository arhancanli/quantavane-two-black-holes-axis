# The numbers in the corollary for unequal areas and in the proposition on any number of black holes. Unit of area: 12 pi/Lambda.
from fractions import Fraction as Q
from math import sqrt
good=True
def check(name,ok):
    global good; good&=bool(ok); print("%-112s %s"%(name,"ok" if ok else "FAILED"))
phi=lambda a:(1-a-sqrt(a*(2-3*a)))/2 if a<=.5 else 0.
p=lambda a:(2-a-sqrt(a*(4-3*a)))/2
X=lambda a,b,c:a+b+c+sqrt(c*(a+b))
g=[i/400 for i in range(1,200)]
check("phi(a) + a + sqrt(a phi(a)) = 1/2, phi(phi(a)) = a, p(a) + a + sqrt(a p(a)) = 1",all(abs(phi(a)+a+sqrt(a*phi(a))-.5)<1e-12 and abs(phi(phi(a))-a)<1e-7 and abs(p(a)+a+sqrt(a*p(a))-1)<1e-12 for a in g))
y=1.5*(1-1/(2*sqrt(3))-sqrt(1/sqrt(3)-.25)); k=(2+y+sqrt(1+y))/3
check("y = 3 phi(1/3 - phi(1/3)) = %.6f, constant %.6f"%(y,k),abs(y-3*phi(1/3-phi(1/3)))<1e-12 and .2087<y<.2088 and 1.10273<k<1.10274)
check("it is the value at A_1 = A_c = 1/3, A_2 = y/3",abs(X(1/3,y/3,1/3)-k)<1e-12 and abs(phi(1/3)+phi(y/3)-1/3)<1e-12)
E=lambda r:sqrt(2-3*r*r)-sqrt(4-3*r*r)+y*r+sqrt(y)*sqrt(2-3*y*r*r); R=1/sqrt(3)
v=[E(R*i/1000) for i in range(1000)]+[E(R*(1-1e-13))]
check("E > 0 at the left end, 0 at the right end, concave on the grid",v[0]>.06 and abs(v[-1])<1e-5 and min(v[:-1])>0 and all(v[i-1]+v[i+1]-2*v[i]<0 for i in range(1,999)))
def grid(amax,n=300):
    best=(0,)
    for i in range(1,n+1):
        a=amax*i/n
        for j in range(1,n+1):
            b=a*j/n; c=min(phi(a)+phi(b),p(a)); best=max(best,(X(a,b,c),a,b,c))
    return best
m=grid(1/3); check("largest value on a grid with A_2 <= A_1 <= 1/3: %.5f"%m[0],1.101<m[0]<=k+1e-12)
m=grid(.5); check("control: without A_1 <= 1/3 the grid contains larger values: %.4f"%m[0],m[0]>1.12)
check("list of version 2.0, for A_1 = 1/3 and without A_1 <= A_c: 1.0016, 1.0134, 1.0364, 1.0754, 1.0496",[round(X(1/3,q/3,min(phi(1/3)+phi(q/3),1/3)),4) for q in (.9,.7,.5,.3,.1)]==[1.0016,1.0134,1.0364,1.0754,1.0496])
# polynomials of the proposition, exact: (3K - s)(t q^2 + u) - s(5 - 6q^3) + 3K(1 - 2q^3), s = 1 + q + q^2
def poly(K3,t,u):
    def mul(a,b):
        c=[Q(0)]*(len(a)+len(b)-1)
        for i,x in enumerate(a):
            for j,z in enumerate(b): c[i+j]+=x*z
        return c
    s=[Q(1),Q(1),Q(1)]; A=mul([K3-1,Q(-1),Q(-1)],[u,Q(0),t]); B=mul(s,[Q(5),0,0,Q(-6)]); C=[K3,0,0,-2*K3]; n=max(map(len,(A,B,C)))
    at=lambda P,i:P[i] if i<len(P) else 0
    return [at(A,i)-at(B,i)+at(C,i) for i in range(n)]
ev=lambda P,q:sum(c*q**i for i,c in enumerate(P)); d=lambda P:[i*c for i,c in enumerate(P)][1:]
def least(P,a,b,n=400): # lower bound of a polynomial on [a,b]: value at the left end of each interval minus a bound for the derivative
    M=sum(abs(c)*max(abs(a),abs(b))**i for i,c in enumerate(d(P))); h=(b-a)/n; return min(ev(P,a+h*i) for i in range(n+1))-M*h
G=poly(Q('4.143'),Q('3.852'),Q('0.8675')); q0=Q('0.5693')
check("1.381: value at .5693 %.6f > .0032, slope %.6f in (0, .0052), second derivative > 0 on [0,1]"%(ev(G,q0),ev(d(G),q0)),ev(G,q0)>Q('.0032') and 0<ev(d(G),q0)<Q('.0052') and least(d(d(G)),Q(0),Q(1))>0 and Q('.0032')>q0*Q('.0052'))
H=poly(Q('3.87'),Q('4.53'),Q('0.5435')); q1=Q('0.7885')
check("1.29: value at .7885 %.6f > .018, slope > 0 on [.7885,1]"%ev(H,q1),ev(H,q1)>Q('.018') and least(d(H),q1,Q(1),1500)>0)
tan=lambda t,u:t**2>0 and all((1+2*q*q)**3>=(t*q*q+u)**2 for q in (Q(i,200) for i in range(201)))
check("tangents lie below (1 + 2q^2)^(3/2)",tan(Q('3.852'),Q('0.8675')) and tan(Q('4.53'),Q('0.5435')))
s=1+q1+q1*q1; r=s-Q('1.29')*(1+q1*q1/2); check("s/(1 + q/sqrt2 + q^2/2) < 1.29 at .7885",r>0 and 2*r*r<(Q('1.29')*q1)**2)
G2=poly(Q('4.14'),Q('3.852'),Q('0.8675')); check("control: with 1.38 in the place of 1.381 the polynomial is negative somewhere",min(ev(G2,Q(i,100)) for i in range(101))<0)
check("1 + sqrt2/3 < 1.4715",1+sqrt(2)/3<1.4715)
print("RESULT ALL CHECKS PASSED" if good else "RESULT SOME CHECK FAILED")
