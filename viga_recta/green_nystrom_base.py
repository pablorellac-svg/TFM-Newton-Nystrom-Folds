"""Viga-arco rebajada von Karman, Nyström-Gauss del Green de -d².

Unidades: m, kN, kN/m². Dos apoyos articulados con u(0)=u(L)=0,
w(0)=w(L)=w''(0)=w''(L)=0. Sin deformación cortante ni carga axial externa.
La carga transversal es una fuerza puntual central P, positiva hacia abajo.
La variable v=-w'' y w=K v donde K es el inverso Dirichlet de -d².

F(v,P)=EI v+N(v)(K v-z0)-P*g,
N=EA/(2L) sum_i wi vi((K v)_i-2 z0_i),
g_i=G(x_i,L/2).

La discretización Nyström usa Green simétrico evaluado en nodos Gauss
más pesos positivos. W K es simétrica. La función de Green es C0 en su diagonal:
ninguna ordenación de convergencia se presupone sin contrastes numéricos.
"""
from __future__ import annotations
from dataclasses import dataclass
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.linalg import solve

@dataclass(frozen=True)
class Parametros:
    L:float=4.0
    E:float=30_000_000.0
    b:float=.20
    h:float=.10
    mu:float=.25
    @property
    def A(self): return self.b*self.h
    @property
    def I(self): return self.b*self.h**3/12
    @property
    def a(self): return 2*np.sqrt(self.I/self.A/self.mu)
    @property
    def k(self): return np.pi/self.L
    @property
    def P_escala(self): return self.E*self.A*self.L*self.k**4*self.a**3/8


def green(x,s,L):
    x=np.asarray(x); s=np.asarray(s)
    return np.minimum(x,s)*(L-np.maximum(x,s))/L

class ModeloArco:
    def __init__(self,m:int=8,q:int=2,par:Parametros=None):
        self.par=par if par is not None else Parametros()
        assert m>=1 and q>=2
        self.m=m; self.q=q
        z,wi=leggauss(q)
        edges=np.linspace(0,self.par.L,m+1)
        self.x=np.concatenate([edges[j]+(z+1)*(edges[j+1]-edges[j])/2 for j in range(m)])
        self.wt=np.tile(wi,m)*(self.par.L/m/2)
        self.n=len(self.x)
        self.G=green(self.x[:,None],self.x[None,:],self.par.L)
        self.K=self.G*self.wt[None,:]
        self.z0=self.par.a*np.sin(self.par.k*self.x)
        self.g=green(self.x,self.par.L/2,self.par.L)
        self.c=self.wt*self.g # w(L/2)=c @ v, by Green reciprocity
        self.EI=self.par.E*self.par.I
        self.EA=self.par.E*self.par.A
        assert np.allclose(self.wt[:,None]*self.K,(self.wt[:,None]*self.K).T,atol=1e-12)
    def fields(self,v):
        w=self.K@v
        h=w-self.z0
        N=self.EA/(2*self.par.L)*np.dot(self.wt*v,w-2*self.z0)
        return w,h,N
    def residual(self,v,P):
        w,h,N=self.fields(v)
        return self.EI*v+N*h-P*self.g
    def jacobian(self,v):
        w,h,N=self.fields(v)
        return self.EI*np.eye(self.n)+N*self.K+(self.EA/self.par.L)*np.outer(h,self.wt*h)
    def hessian_phi(self,v,phi):
        _,h,_=self.fields(v)
        W=self.wt
        Kphi=self.K@phi
        return self.EA/self.par.L*(np.outer(h,W*Kphi) +np.dot(W*h,phi)*self.K+np.outer(Kphi,W*h))
    def fold_system(self,X,ell,with_jac=True):
        n=self.n
        v=X[:n]; P=X[n]; phi=X[n+1:]
        J=self.jacobian(v)
        F=np.r_[self.residual(v,P),J@phi,np.dot(ell,phi)-1]
        if not with_jac: return F
        H=self.hessian_phi(v,phi)
        A=np.zeros((2*n+1,2*n+1))
        A[:n,:n]=J; A[:n,n]=-self.g
        A[n:2*n,:n]=H; A[n:2*n,n+1:]=J
        A[-1,n+1:]=ell
        return F,A
    def mode(self):
        v=self.par.k**2*np.sin(self.par.k*self.x)
        return v / np.max(v)
    def seed(self,s=.5):
        d=self.par.a*s
        v=d*self.par.k**2*np.sin(self.par.k*self.x)
        p=self.par.P_escala*(s**3-3*s*s+(2+self.par.mu)*s)
        return v,p
    def solve_at_d(self,d,v0=None,P0=None,rtol=5e-12,maxiter=25):
        if v0 is None or P0 is None: v,P=self.seed(s=d/self.par.a)
        else: v=v0.copy();P=float(P0)
        for j in range(maxiter):
            F=np.r_[self.residual(v,P), self.c@v-d]
            if np.linalg.norm(F,np.inf)<rtol: return v,P,j,np.linalg.norm(F,np.inf)
            J=self.jacobian(v)
            A=np.zeros((self.n+1,self.n+1))
            A[:self.n,:self.n]=J;A[:self.n,-1]=-self.g;A[-1,:self.n]=self.c
            dvp=solve(A,-F,assume_a='gen',check_finite=False)
            v+=dvp[:-1];P+=dvp[-1]
        raise RuntimeError(f'newton at d did not converge m={self.m}, d={d}, residual={np.linalg.norm(F,np.inf):.3e}')
    def solve_fold(self,s=.5,seed=None,maxiter=40,rtol=5e-11):
        if seed is None: v,P=self.seed(s=s)
        else: v,P=seed
        phi0=self.mode(); ell=phi0/(phi0@phi0)
        X=np.r_[v,P,phi0]
        for j in range(maxiter):
            F,A=self.fold_system(X,ell)
            norm=np.linalg.norm(F,np.inf)
            if norm<rtol:
                return self.inspect_fold(X,ell,it=j)
            delta=solve(A,-F,assume_a='gen',check_finite=False)
            alpha=1.
            while alpha>1/1024:
                trial=X+alpha*delta
                if np.linalg.norm(self.fold_system(trial,ell,False),np.inf)<norm*(1-1e-4*alpha): break
                alpha*=.5
            X=trial
        raise RuntimeError(f'fold Newton not converged m={self.m}, s={s}, res={norm:.3e}')
    def inspect_fold(self,X,ell,it=0):
        n=self.n; v=X[:n];P=X[n];phi=X[n+1:]
        F,A=self.fold_system(X,ell)
        J=self.jacobian(v)
        # Left null vector from J transpose (ill-scaled raw basis but invariant effects).
        U,S,Vt=np.linalg.svd(J, full_matrices=False)
        psi=U[:,-1]
        tau=-psi@self.g
        Hphi=self.hessian_phi(v,phi)@phi
        gamma=psi@Hphi
        if abs(tau)<1e-10 or abs(gamma)<1e-10 or S[-1]>1e-5:
            raise RuntimeError(f'fold diagnostic degenerate m={self.m}: sv={S[-1]}, tau={tau}, gamma={gamma}')
        return dict(v=v.copy(),P=float(P),phi=phi.copy(),ell=ell.copy(),d=float(self.c@v),N=float(self.fields(v)[2]),iters=it,
                    residual=float(np.linalg.norm(F,np.inf)),sigma_min=float(S[-1]),sigma_2=float(S[-2]) if len(S)>1 else None,
                    tau=float(tau),gamma=float(gamma),smallest_aug_sv=float(np.linalg.svd(A,compute_uv=False)[-1]))
    def evaluate_at(self,x,v):
        x=np.asarray(x,dtype=float)
        return green(x[:,None],self.x[None,:],self.par.L)@(self.wt*v)


def reference_one_mode(par=None):
    par=par or Parametros()
    roots=[1-np.sqrt((1-par.mu)/3),1+np.sqrt((1-par.mu)/3)]
    return [{'s':float(s),'d':float(s*par.a),'P':float(par.P_escala*(s**3-3*s*s+(2+par.mu)*s)),
             'second_derivative':float(6*s-6)} for s in roots]
