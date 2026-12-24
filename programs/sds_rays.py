# Floating point. Light rays in de Sitter and Schwarzschild-de Sitter space, Lambda = 3.
# (1) de Sitter space: C = 1 - x cos(th) and b = cos(th) for rays from the point x of the axis to the circle th of the horizon.
# (2) Schwarzschild-de Sitter space: the inequality for the part of the region next to the black hole, for rays from its north pole.
# (3) Schwarzschild-de Sitter space: B = F/C^2 does not decrease along the axis, and 1/B + (int V dl) does not increase where B > 0.
import numpy as np
good=True
def check(name,ok):
    global good; good&=bool(ok); print("%-108s %s"%(name,"ok" if ok else "FAILED"))
X0,W0=np.polynomial.legendre.leggauss(600)
def quad(a,b): return a+(b-a)*(X0+1)/2,(b-a)/2*W0
# (1) half sphere p = (X,Y,V), axis Y = 0, north = +X. The optical geodesics are the chords in the disc (X,Y). W = V*Y.
def ds(x,th,weight=True):
    e=np.array([np.cos(th),np.sin(th)]); s=np.array([x,0.]); w,ww=quad(0,1); u=1-w**2; d=e-s   # u = 1 - w^2 removes the root at the horizon
    P=s[:,None]+u*d[:,None]; V=np.sqrt(1-P[0]**2-P[1]**2); p=np.vstack([P,V])
    dp=np.vstack([d[0]*np.ones_like(u),d[1]*np.ones_like(u),-(P[0]*d[0]+P[1]*d[1])/V]); sp=np.sqrt((dp**2).sum(0)); T=dp/sp
    N=np.cross(p.T,T.T).T; N=N*np.sign(-N[0]*np.sin(th)+N[1]*np.cos(th))                       # unit normal, to the south
    dl=sp*2*w*ww; NW=N[1]*V+N[2]*P[1] if weight else N[1]
    return np.sum(V*dl),np.sum(NW*dl)
err=wrong=0
for x in (-.7,-.2,0.,.35,.8):
    for th in (.3,1.,1.6,2.4,2.9):
        C,F=ds(x,th); err=max(err,abs(C-(1-x*np.cos(th))),abs(F/C-np.cos(th))); wrong=max(wrong,abs(ds(x,th,False)[1]/C-np.cos(th)))
check("de Sitter: C = 1 - x cos th, b = cos th, 25 rays, largest error %.1e"%err,err<1e-7)
check("control: with N(rho) in the place of N(V rho) the error is %.2f"%wrong,wrong>.05)
# (2), (3) f = 1 - 2m/r - r^2, ray from (r0, polar angle 0) outwards with impact parameter j
def horizons(m):
    r=np.sort(np.roots([1,0,-1,2*m]).real); return r[1],r[2]
x2,w2=np.polynomial.legendre.leggauss(8)
def nodes(a,b):                         # composite rule on 300 intervals with constant ratio of the ends
    g=np.geomspace(a,b,301); h=(g[1:]-g[:-1])/2; return (g[:-1,None]+h[:,None]*(x2+1)).ravel(),(h[:,None]*w2).ravel()
def ray(m,r0,j,rc):
    r,w=nodes(r0,rc); f=1-2*m/r-r*r; q=1/np.sqrt(1-j*j*f/r**2)
    th=cum(r0,r,m,j)
    C=np.sum(w*q); F=np.sum(w*(np.cos(th)-(j/r)*(1-m/r-2*r*r)*np.sin(th)*q)); return total(r0,rc,m,j),C,F
x1,w1=np.polynomial.legendre.leggauss(12)
def ang(a,b,m,j):                       # integral of dth/dr over the intervals [a_i,b_i]
    r=a[:,None]+(b-a)[:,None]*(x1+1)/2; f=1-2*m/r-r*r; return ((b-a)/2)*np.sum(w1*j/r**2/np.sqrt(1-j*j*f/r**2),axis=1)
def cum(r0,r,m,j): a=np.concatenate([[r0],r[:-1]]); return np.cumsum(ang(a,r,m,j))
def total(r0,rc,m,j): g=np.geomspace(r0,rc,301); return np.sum(ang(g[:-1],g[1:],m,j))
def shoot(m,r0,rc,th,jmax):             # impact parameter of the ray that arrives at the angle th; None if it is not an outgoing ray
    a,b=0.,jmax*(1-1e-7)
    if total(r0,rc,m,b)<th: return None
    for _ in range(45):
        c=(a+b)/2; a,b=(c,b) if total(r0,rc,m,c)<th else (a,c)
    return (a+b)/2
least=9; viol=0; n=0; near=0
for m in (.01,.05,.1,.15,.18):
    rb,rc=horizons(m); jm=1/np.sqrt(1/(27*m*m)-1)
    for th in (.02,.3,.7,1.1,1.57,2.,2.5,3.,3.12):
        j=shoot(m,rb,rc,th,jm); _,C,F=ray(m,rb,j,rc); b=F/C; al=(1+np.cos(th))/2; L=2*(rb**2+al*rc**2+np.sqrt(al)*rb*rc)
        least=min(least,1+b-L); viol+=L>1+np.cos(th)+1e-9; n+=1; near=max(near,abs(1+b-L)) if th<.03 else near
check("A_1 + al A_c + sqrt(al A_1 A_c) <= 2 pi (1+b): %d rays, least difference %.2e (in units of 2 pi)"%(n,least),least>-1e-9)
check("near the north pole of the horizon the difference is small: %.1e"%near,near<2e-3)
check("control: with cos th in the place of b the inequality fails for %d rays"%viol,viol>0)
bad=badK=cnt=ctl=0
for m in (.02,.08,.15):
    rb,rc=horizons(m)
    for th in (.3,.6,.9,1.2,1.5):
        rows=[]
        for r0 in np.linspace(rb,rb+.45*(rc-rb),7):
            rm=max(r0,3*m); jm=1/np.sqrt((1-2*m/rm)/rm**2-1); j=shoot(m,r0,rc,th,jm)   # f/r^2 is largest at r = 3m
            if j is None: break
            _,C,F=ray(m,r0,j,rc); rows.append((r0,F/C**2))
        for (r1,B1),(r2,B2) in zip(rows,rows[1:]):
            cnt+=1; bad+=B2<B1-1e-9
            if B1>0: badK+=1/B2+(r2-r1)>1/B1+1e-8; ctl+=1/B2+1.5*(r2-r1)>1/B1
check("F/C^2 does not decrease along the axis: %d steps, %d violations"%(cnt,bad),cnt>30 and bad==0)
check("where it is positive, 1/B + int V dl does not increase: %d violations"%badK,badK==0)
check("control: with 1.5 int V dl it does increase in %d steps"%ctl,ctl>0)
print("RESULT ALL CHECKS PASSED" if good else "RESULT SOME CHECK FAILED")
