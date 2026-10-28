"""Viga inicialmente recta, EI y EA constantes, extremos articulados axialmente retenidos.
End shortening Delta>0 prescribed before a midspan transverse point load Q. The material
is LINEAR ELASTIC, geometric axial strain von Karman, midspan point loading.
Reuses R6 Green/Nystrom operators, not its precurvature or axial compatibility.
"""
from __future__ import annotations
from dataclasses import dataclass
import numpy as np
from green_nystrom_base import ModeloArco, Parametros

@dataclass(frozen=True)
class ParamViga(Parametros):
    rho:float=1.20 # N0 / Pcr, compression from imposed axial shortening
    @property
    def Pcr(self):return self.E*self.I*(np.pi/self.L)**2
    @property
    def Delta_cr(self):return self.Pcr*self.L/(self.E*self.A)
    @property
    def Delta(self):return self.rho*self.Delta_cr
    @property
    def N0(self):return self.rho*self.Pcr
    @property
    def klin(self):return self.L*self.k**2*(self.Pcr-self.N0)/2
    @property
    def kcubic(self):return self.E*self.A*self.L*self.k**4/8
    @property
    def afold(self):return np.sqrt(-self.klin/(3*self.kcubic)) if self.klin<0 else float('nan')
    @property
    def a_buckle(self):return np.sqrt(-self.klin/self.kcubic) if self.klin<0 else float('nan')
    @property
    def Qfold(self):return -2*self.klin*self.afold/3 if self.klin<0 else float('nan')

class ModeloRecta(ModeloArco):
    def __init__(self,m=8,q=2,par=None):
        super().__init__(m,q,par or ParamViga())
        self.z0[:]=0.0 # no initial curvature whatsoever
    def fields(self,v):
        w=self.K@v
        N=-self.par.N0+self.EA/(2*self.par.L)*np.dot(self.wt*v,w)
        return w,w,N
    def seed(self,s=1.):
        # s scales analytical fold deflection (negative buckled branch)
        a=-s*self.par.afold
        v=a*self.par.k**2*np.sin(self.par.k*self.x)
        Q=self.par.klin*a+self.par.kcubic*a**3
        return v,Q
    def solve_fold(self,s=1.,seed=None,maxiter=40,rtol=5e-11):
        # parent uses overridden seed and other virtual methods, except direct s value
        return super().solve_fold(s=s,seed=seed,maxiter=maxiter,rtol=rtol)

def referencia_modal(par):
    if par.klin>=0:return dict(hay_fold=False,Q_fold=None,a_fold=None,a_equilibrio=0.,Pcr_kN=par.Pcr)
    return dict(hay_fold=True,Q_fold=par.Qfold,a_fold=-par.afold,
                a_equilibrio=-par.a_buckle,Pcr_kN=par.Pcr)

if __name__=='__main__':
 for r in (.0,.8,1.0,1.05,1.2,1.5):
  p=ParamViga(rho=r)
  print(r,referencia_modal(p))
