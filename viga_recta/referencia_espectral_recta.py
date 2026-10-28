"""Referencia independiente por serie de senos para viga recta precomprimida.
No usa matrices ni interpolacion Nyström del Green.
"""
from __future__ import annotations
import numpy as np
from scipy.optimize import root
from modelo_recta import ParamViga

def evaluar(N,Q,par,nharm=1023):
    nn=np.arange(1,nharm+1,2,dtype=float)
    k=nn*np.pi/par.L
    f=2/par.L*np.sin(nn*np.pi/2)
    D=par.E*par.I*k**4+N*k*k
    a=Q*f/D
    adot=-k*k*a/D
    B=par.E*par.A/4*np.dot(k*k,a*a)
    B_N=par.E*par.A/2*np.dot(k*k*a,adot)
    # Residuo escalar y condicion de singularidad de N implícito.
    R=np.array([N+par.N0-B, 1-B_N])
    d=float(np.dot(a,np.sin(nn*np.pi/2)))
    return R,d,a,k

def fold_espectral(par=None,nharm=1023):
    par=par or ParamViga()
    if par.rho<=1: raise ValueError('No fold de snap bajo carga transversal en rama primaria para rho<=1')
    a0=-par.afold
    Nseed=-par.N0+par.E*par.A*a0*a0*par.k*par.k/4
    qseed=par.Qfold
    fn=lambda zz:evaluar(zz[0],zz[1],par,nharm)[0]
    sol=root(fn,[Nseed,qseed],tol=1e-12)
    r,d,a,k=evaluar(*sol.x,par,nharm)
    if np.linalg.norm(r,np.inf)>1e-6: raise RuntimeError((sol.message,r))
    return {'N_kN':float(sol.x[0]),'Q_kN':float(sol.x[1]),
            'd_m':d,'nharm':nharm,'residual_inf':float(np.linalg.norm(r,np.inf))}

if __name__=='__main__':
 p=ParamViga()
 for n in (3,7,15,63,255,1023,2047):
  print(n,fold_espectral(p,nharm=n))
