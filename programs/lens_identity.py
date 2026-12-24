# Floating point. Test of the identity between two light rays (the sum formula at the end of the proof of the Lemma on F/C^2).
# Coordinates (x,t) in the region between the rays x = x1 and x = x2 that end at the same point; optical metric dt^2 + j^2 dx^2, start curve
# t0(x) = log sqrt(1-x^2), end t -> oo. The functions V, W and the curvature of the optical metric are given freely. No energy condition is used:
# the identity holds without it. For k = 0 the functions belong to de Sitter space, where E and the square vanish.
import numpy as np, scipy.sparse as ss, scipy.sparse.linalg as sl
E_=2e-3; good=True
def check(name,ok):
    global good; good&=bool(ok); print('%-100s %s'%(name,'ok' if ok else 'FAILED'))
c1=((-2,1/12),(-1,-8/12),(1,8/12),(2,-1/12)); c2=((-2,-1/12),(-1,16/12),(0,-30/12),(1,16/12),(2,-1/12))
def setup(k,x0,y0):
    def parts(x,t):
        y=np.exp(t); r=x*x+y*y; X=-x/r; Y2=(y/r)**2
        V=2*y*y0/((x-x0)**2+y**2+y0**2); W=V**2*(r-1)/(2*y); j=1/y
        if k==1: V=V*np.exp(Y2*(.3+X/2)); W=W*np.exp(.4*X+.3*Y2)
        if k==2: V=V*np.exp(Y2*(.3-X)); W=W*np.exp(-.6*X+Y2/5); j=j*np.exp(Y2*(.5+x)*.8)
        return V,W,j
    return parts
def DD(f,*v):
    def g(x,t):
        e=E_
        if v==('x',): return sum(c*f(x+i*e,t) for i,c in c1)/e
        if v==('t',): return sum(c*f(x,t+i*e) for i,c in c1)/e
        if v==('t','t'): return sum(c*f(x,t+i*e) for i,c in c2)/e**2
        if v==('x','x'): return sum(c*f(x+i*e,t) for i,c in c2)/e**2
        return sum(c*d*f(x+i*e,t+k*e) for i,c in c1 for k,d in c1)/e**2
    return g
def run(k,x0,y0,x1,x2,q1,q2,nx,nt,Tm):
    parts=setup(k,x0,y0); fV=lambda a,b: parts(a,b)[0]; fW=lambda a,b: parts(a,b)[1]; fj=lambda a,b: parts(a,b)[2]; fl=lambda a,b: np.log(fV(a,b))
    # F, C on the two end rays; n = -(1/j) d/dx
    B=[]
    for xi in (x1,x2):
        a=.5*np.log(1-xi**2); g,wg=np.polynomial.legendre.leggauss(400); s=a+(g+1)*11; w=wg*11
        F=-np.sum(w*DD(fW,'x')(xi,s)/fj(xi,s)); C=np.sum(w*fV(xi,s)**2); B.append((F,C))
    (F1,C1),(F2,C2)=B; a1,a2=q1/C1,q2/C2
    xs=np.linspace(x1,x2,nx+1); ts=np.linspace(0,Tm,nt+1); hx=xs[1]-xs[0]; ht=ts[1]-ts[0]
    N=(nx+1)*(nt+1); idx=np.arange(N).reshape(nx+1,nt+1)
    A=ss.csr_matrix((N,N)); g=1/np.sqrt(3)
    el=[idx[:-1,:-1].ravel(),idx[1:,:-1].ravel(),idx[:-1,1:].ravel(),idx[1:,1:].ravel()]
    xm=(xs[:-1]+xs[1:])/2; tm=(ts[:-1]+ts[1:])/2; rows=[];cols=[];vals=[]
    for sx in (-g,g):
        for st in (-g,g):
            XX,TT=np.meshgrid(xm+sx*hx/2,tm+st*ht/2,indexing='ij'); t0=.5*np.log(1-XX**2); z=np.exp(-2*TT); J=1-2*t0*z; d0=-XX/(1-XX**2)*z; tt=t0*z+TT
            v=1/fV(XX,tt)**2; jj=fj(XX,tt)*np.ones_like(XX)
            Nx=[-(1-st)/2/hx,(1-st)/2/hx,-(1+st)/2/hx,(1+st)/2/hx]; Nt=[-(1-sx)/2/ht,-(1+sx)/2/ht,(1-sx)/2/ht,(1+sx)/2/ht]
            for a in range(4):
                for b in range(4):
                    px,pt,rx,rt=Nx[a]-d0*Nt[a]/J,Nt[a]/J,Nx[b]-d0*Nt[b]/J,Nt[b]/J
                    rows.append(el[a]);cols.append(el[b]);vals.append((v*(pt*rt*jj+px*rx/jj)*J*hx*ht/4).ravel())
    A=ss.csr_matrix((np.concatenate(vals),(np.concatenate(rows),np.concatenate(cols))),shape=(N,N))
    P=np.zeros((nx+1,nt+1)); q=q1+(q2-q1)*(xs-x1)/(x2-x1)
    def sg(xi,s0):
        gg,wg=np.polynomial.legendre.leggauss(200); return np.array([np.sum(wg*8*fV(xi,s+(gg+1)*8)**2) for s in s0])
    P[:,0]=-q
    e1=-a1*sg(x1,.5*np.log(1-x1**2)*np.exp(-2*ts)+ts); e2=-a2*sg(x2,.5*np.log(1-x2**2)*np.exp(-2*ts)+ts); P[0]=e1; P[-1]=e2
    t0=.5*np.log(1-xs**2); aa=a1+(a2-a1)*(xs-x1)/(x2-x1); P[:,-1]=-aa*np.array([sg(xi,[s*np.exp(-2*Tm)+Tm])[0] for xi,s in zip(xs,t0)])
    fr=np.zeros_like(P,bool); fr[1:-1,1:-1]=True; I=idx[fr]; O=idx[~fr]
    p=P.ravel().copy(); p[I]=sl.spsolve(A[I][:,I].tocsc(),-A[I][:,O]@p[O]); P=p.reshape(P.shape)
    XX,TT=np.meshgrid(xs,ts,indexing='ij'); z=np.exp(-2*TT); t9=.5*np.log(1-XX**2); J=1-2*t9*z; d0=-XX/(1-XX**2)*z; tt=t9*z+TT
    dt=lambda u: np.gradient(u,ht,axis=1,edge_order=2)/J; dx=lambda u: np.gradient(u,hx,axis=0,edge_order=2)-d0*dt(u)
    ev=lambda e: e(XX,tt)*np.ones_like(XX)
    v,w,jj,jt,jx,jtt=ev(fV),ev(fW),ev(fj),ev(DD(fj,'t')),ev(DD(fj,'x')),ev(DD(fj,'t','t'))
    Zt=dx(P)/(jj*v**2); Zx=-dt(P)/(v**2*jj)
    Mtt=dt(Zt); Mxt=(dx(Zt)-jj*jt*Zx)/jj; Mtx=jj*(dt(Zx)+jt/jj*Zx); Mxx=dx(Zx)+jt/jj*Zt+jx/jj*Zx
    S2=.5*(Mtt-Mxx)**2+.5*(Mtx+Mxt)**2
    Wt,Wx,Wtt,Wxt,Wxx=[ev(DD(fW,*q_)) for q_ in (('t',),('x',),('t','t'),('x','t'),('x','x'))]
    H=Wtt*Zt**2+2*(Wxt-jt/jj*Wx)*Zt*Zx+(Wxx+jj*jt*Wt-jx/jj*Wx)*Zx**2
    ZW=Wt*Zt+Wx*Zx; ZV=ev(DD(fl,'t'))*Zt+ev(DD(fl,'x'))*Zx
    WE=w*(-jtt/jj)*(Zt**2+jj**2*Zx**2)-H+4*ZW*ZV-2*w*ZV**2
    wx=np.ones(nx+1);wx[0]=wx[-1]=.5; wt=np.ones(nt+1);wt[0]=wt[-1]=.5; m=np.outer(wx,wt)*hx*ht*jj*J
    IE,IS=np.sum(m*WE),np.sum(m*w*S2)
    L=22.; c=np.mean([fW(xi,L)/fj(xi,L)*(1/(x2-x1)) for xi in (x1,x2)])   # lim W/width, kap = 1
    corner=(a2-a1)**2*c/2
    # axis: Z_r^2 dW/dr per optical length = (tangential psi derivative)^2/V^4 * |grad W|
    s_x=xs; g0=np.sqrt(fj(s_x,t0)**2+(-s_x/(1-s_x**2))**2); grad=np.sqrt(DD(fW,'t')(s_x,t0)**2+(DD(fW,'x')(s_x,t0)/fj(s_x,t0))**2)
    qs=(q2-q1)/(x2-x1)/g0; ax=np.trapezoid(qs**2/fV(s_x,t0)**4*grad*g0,s_x)
    lhs=q2**2*F2/C2**2-q1**2*F1/C1**2+ax
    return_=(lhs,IE,IS,corner)
    print(f"k={k} x1={x1} x2={x2} q=({q1},{q2}) grid {nx}x{nt} T={Tm}: b1={F1/C1:+.4f} b2={F2/C2:+.4f} | left {lhs:.5f} = q2^2B2-q1^2B1 {lhs-ax:.5f} + axis {ax:.5f} | right {IE+IS+corner:.5f} = int W E {IE:.5f} + square {IS:.5f} + end {corner:.5f}",flush=True)
    return return_
cases=((0,.2,.9797958971132712,-.5,.6,1.,1.),(0,-.5,.8660254037844386,-.3,.7,1.,1.4),(1,.2,.9797958971132712,-.5,.6,1.,1.),(2,.2,.9797958971132712,-.5,.6,1.,1.),(2,-.3,.9539392014169456,-.7,.4,1.,.6))
coarse=[run(*c,50,400,3.) for c in cases]; fine=[run(*c,100,1200,4.5) for c in cases]
gap=lambda R:max(abs(l-(a+b+c)) for l,a,b,c in R)
check("the two sides agree: largest difference %.1e on the coarse grid, %.1e on the fine grid"%(gap(coarse),gap(fine)),gap(coarse)<3e-3 and gap(fine)<5e-4)
check("de Sitter space, q = 1: E and the square vanish (%.1e, %.1e)"%(abs(fine[0][1]),fine[0][2]),abs(fine[0][1])<1e-5 and fine[0][2]<5e-5)
check("control: without the term at the end point the sides differ by more than .04 in %d of 5 cases"%sum(abs(l-a-b)>.04 for l,a,b,c in fine),sum(abs(l-a-b)>.04 for l,a,b,c in fine)>=4)
check("control: without the square they differ by more than .003 in %d of 5 cases"%sum(abs(l-a-c)>.003 for l,a,b,c in fine),sum(abs(l-a-c)>.003 for l,a,b,c in fine)>=4)
print("RESULT ALL CHECKS PASSED" if good else "RESULT SOME CHECK FAILED")
