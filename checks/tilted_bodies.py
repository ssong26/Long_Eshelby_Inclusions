"""Bodies that satisfy condition (F) exactly up to discretisation, and the integral J.

Coordinates (s, z, y): s is the long axis, e = (cos gamma, sin gamma, 0).
A body is {D r(w) w}, D = diag(a,1,1), w on the unit sphere. The surface is found
from the integral equation  Newtonian potential = interior quadratic of the spheroid
+ kap * Re zeta^n  on the surface. J is computed as a double surface integral.
"""

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import sph_harm_y, lpmv
from math import factorial
class Sh:
    def __init__(S,a,Lm=10,gam=np.pi/4,Ns=48,Nf=28):
        S.a=a; S.Lm=Lm; S.D=np.array([a,1.,1.]); S.gam=gam; S.e=np.array([np.cos(gam),np.sin(gam),0.])
        S.lm=[(l,m) for l in range(Lm+1) for m in range(min(l,6)+1)]
        t,w=leggauss(Ns); t=(t+1)/2; w=w/2; tt=t*t*(3-2*t); be=np.arcsinh(2*a); S.wt=np.sinh(be*tt)/np.sinh(be); S.dwt=w*be*np.cosh(be*tt)/np.sinh(be)*6*t*(1-t)
        t,w=leggauss(Nf); t=(t+1)/2; w=w/2; S.pt=np.pi*t**3; S.dpt=np.pi*3*t**2*w
        # interior potential of the spheroid: W = C - (As s^2 + Ap rho^2)/2
        from scipy.integrate import quad
        f=lambda k: quad(lambda x: k(np.exp(x))*np.exp(x),-40,60,limit=400,epsabs=1e-15,epsrel=1e-13)[0]
        R=lambda t: np.sqrt(a*a+t)*(1+t)
        S.C=a/4*f(lambda t:1/R(t)); S.As=a/2*f(lambda t:1/(R(t)*(a*a+t))); S.Ap=a/2*f(lambda t:1/(R(t)*(1+t)))
    def Pl(S,u):  # normalised associated Legendre and u-derivative
        P={}
        s2=np.maximum(1-u*u,1e-300)
        for l,m in S.lm:
            n=np.sqrt((2*l+1)*factorial(l-m)/factorial(l+m))
            p=lpmv(m,l,u); q=lpmv(m,l-1,u) if l-1>=m else 0*u
            P[l,m]=(n*p, n*((l+m)*q-l*u*p)/s2)
        return P
    def rad(S,c,u,f,P=None):
        if P is None: P=S.Pl(u)
        r=np.zeros((len(u),len(f))); ru=r.copy(); rf=r.copy()
        for k,(l,m) in enumerate(S.lm):
            if c[k]==0: continue
            C=np.cos(m*f); p,dp=P[l,m]
            r+=c[k]*np.outer(p,C); ru+=c[k]*np.outer(dp,C); rf-=c[k]*m*np.outer(p,np.sin(m*f))
        return 1+r,ru,rf
    def surf(S,c,u,f,P=None):
        r,ru,rf=S.rad(c,u,f,P); sn=np.sqrt(1-u*u)[:,None]; U=u[:,None]; cf,sf=np.cos(f)[None],np.sin(f)[None]
        w=np.stack([U+0*cf,sn*cf,sn*sf],-1); th=np.stack([-sn+0*cf,U*cf,U*sf],-1); ph=np.stack([0*sn-0*sf,-sf+0*sn,cf+0*sn],-1)
        nd=r[...,None]**2*w-r[...,None]*(th*(-sn*ru)[...,None]+ph*(rf/sn)[...,None])
        return S.D*r[...,None]*w, nd*(S.D.prod()/S.D)
    def inner(S,c,u0):  # u nodes graded at u0 ; list of (u,wu)
        u=np.concatenate([u0+(1-u0)*S.wt,u0-(1+u0)*S.wt]); w=np.concatenate([(1-u0)*S.dwt,(1+u0)*S.dwt]); return u,w
    def fin(S,f0): return np.concatenate([f0+S.pt,f0-S.pt]),np.concatenate([S.dpt,S.dpt])
    def targets(S,Nu,Nf):
        t,w=leggauss(Nu); f=(np.arange(Nf)+.5)*np.pi/Nf; return t,w,f,np.full(Nf,2*np.pi/Nf)
    def loop(S,c,Nu,Nf,fun):
        t,w,f,wf=S.targets(Nu,Nf); out=np.zeros((Nu,Nf)); X,NX=S.surf(c,t,f)
        for i in range(Nu):
            u,wu=S.inner(c,t[i]); P=S.Pl(u)
            for j in range(Nf):
                ff,wff=S.fin(f[j]); Y,NY=S.surf(c,u,ff,P); r=Y-X[i,j]
                out[i,j]=np.sum(wu[:,None]*wff[None]*fun(r,NY,NX[i,j]))
        return t,w,f,wf,X,out
    def W(S,c,Nu,Nf):
        return S.loop(c,Nu,Nf,lambda r,NY,nx:(r*NY).sum(-1)/np.sqrt((r*r).sum(-1))/(8*np.pi))
    def harm(S,X,n,kap):
        s,z,y=X[...,0],X[...,1],X[...,2]; g=S.gam
        # e=(cos g, sin g,0): linear form (1,-cot g, i/sin g) is null and orthogonal to e
        ze=(s-z/np.tan(g)+1j*y/np.sin(g))/S.a; return kap*(ze**n).real
    def res(S,c,n,kap,Nu,Nf):
        t,w,f,wf,X,Wv=S.W(c,Nu,Nf)
        q=S.C-.5*(S.As*X[...,0]**2+S.Ap*(X[...,1]**2+X[...,2]**2))
        return t,w,f,wf,Wv-q-S.harm(X,n,kap)
    def proj(S,t,w,f,wf,g):
        P=S.Pl(t); return np.array([np.sum(w[:,None]*wf[None]*g*np.outer(P[l,m][0],np.cos(m*f)))/(4*np.pi*(1 if m==0 else .5)) for l,m in S.lm])
    def eig_exact(S):
        a=S.a; fo=np.sqrt(a*a-1); x=a/fo
        import mpmath as mp
        lam=[]
        for l,m in S.lm:
            p=mp.legenp(l,m,x,type=3); q=mp.legenq(l,m,x,type=3)
            v=mp.fabs(p*q)*mp.factorial(l-m)/mp.factorial(l+m); lam.append(float(v)*a/fo)
        return np.array(lam)
    def solve(S,n,kap,Nu=14,Nf=8,c=None,it=40,tol=1e-10,verb=0):
        lam=S.eig_exact(); c=np.zeros(len(S.lm)) if c is None else c.copy(); hist=[]
        for k in range(it):
            t,w,f,wf,r=S.res(c,n,kap,Nu,Nf); p=S.proj(t,w,f,wf,r); c=c-p/lam; hist.append(np.abs(r).max())
            if np.abs(p/lam).max()<tol or not np.isfinite(hist[-1]) or hist[-1]>1e2: break
        return c,hist
    def mom(S,c):
        t,w=leggauss(40); f=(np.arange(40)+.5)*2*np.pi/40; X,N=S.surf(c,t,f); ww=w[:,None]*2*np.pi/40
        fl=(X*N).sum(-1)*ww; V=fl.sum()/3; cen=(X*fl[...,None]).sum((0,1))/4/V
        M=np.einsum('ij,ijk,ijl->kl',fl,X,X)/5-V*np.outer(cen,cen); return V,cen,M
    def J(S,c,Nu=20,Nf=10):
        V,cen,M=S.mom(c); Mi=np.linalg.inv(M)
        def fun(r,NY,nx):
            r2=(r*r).sum(-1); q=((r@Mi)*r).sum(-1); return -q*(3*(r@S.e)**2-r2)/r2**2.5*(r@nx)*(r*NY).sum(-1)/6
        t,w,f,wf,X,o=S.loop(c,Nu,Nf,fun); return float((w[:,None]*wf[None]*o).sum()),M
