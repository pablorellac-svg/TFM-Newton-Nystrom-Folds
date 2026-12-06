"""Diagnóstico del anexo B; utiliza los módulos originales sin alterar sus resultados.
Ejecutar desde cualquier directorio: python verificar_recorrido.py.
"""
from pathlib import Path
import sys, json
import numpy as np
from scipy.linalg import solve
BASE=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(BASE/'bratu'))
from verificar_R4 import matrix, augmented, solve_fold, estimate
sys.path.insert(0,str(BASE/'viga_recta'))
from modelo_recta import ModeloRecta
from estudio import transfer, estimador

def blocknorm(r,n): return [float(np.max(abs(r[:n]))),float(np.max(abs(r[n:2*n]))),float(abs(r[-1]))]
def adj_diag(r,J,A,b,selector):
    psi=np.linalg.svd(A,full_matrices=False)[0][:,-1]
    if psi@b>0: psi=-psi
    psi/=np.linalg.norm(psi,1)
    q=np.eye(len(r))[selector]; adj=solve(J.T,q)
    d=solve(J,-r)
    return dict(numerador=float(psi@r[:len(b)]),denominador=float(psi@b),etaR=float(-psi@r[:len(b)]/(psi@b)),etaA=float(-adj@r),newton_param=float(d[selector]),residuos=blocknorm(r,len(b)))

n=11; nf=21;x=np.linspace(0,1,n);K=matrix(x,n,'PI2'); z0=np.r_[1.1*np.sin(np.pi*x),np.sin(np.pi*x),3.5];g,J,A,b=augmented(z0,K);dz=solve(J,-g)
f=solve_fold(n,'PI2');F=solve_fold(nf,'PI2');z=f['z'];T=matrix(np.linspace(0,1,nf),n,'PI2'); ph=z[-1]*T@(np.exp(z[:n])*z[n:2*n]);zt=np.r_[z[-1]*T@np.exp(z[:n]),ph/ph[nf//2],z[-1]]; gg,JJ,AA,bb=augmented(zt,F['K']);
B=dict(K_centro_centro=float(K[5,5]),r0=blocknorm(g,n),delta_lambda0=float(dz[-1]),delta_u_central0=float(dz[5]),r1=blocknorm(augmented(z0+dz,K)[0],n),lambda_fold=float(z[-1]),u_central=float(z[5]),phi_central=float(z[n+5]),nfev=f['nfev'],residuo=f['residual'],tau=f['tau'],gamma=f['gamma'],sigma2=f['sigma_penultima'],lambda_fino=float(F['z'][-1]),adjunto=adj_diag(gg,JJ,AA,bb,-1),estimacion=estimate(f,F))
M=ModeloRecta(8);Mf=ModeloRecta(16);v,Q=M.seed();phi=M.mode();ell=phi/(phi@phi);X=np.r_[v,Q,phi];g,J=M.fold_system(X,ell);dz=solve(J,-g);f=M.solve_fold();F=Mf.solve_fold();vt=transfer(M,Mf,f['v']);ph=transfer(M,Mf,f['phi']);ellt=Mf.mode();ellt/=ellt@ellt;zt=np.r_[vt,f['P'],ph/(ellt@ph)];gg,JJ=Mf.fold_system(zt,ellt); etaR,etaA,rr=estimador(M,f,Mf)
V=dict(x1=float(M.x[0]),x2=float(M.x[1]),K11=float(M.K[0,0]),g1=float(M.g[0]),omega=float(M.wt[0]),Q0=float(Q),v01=float(v[0]),N0=float(M.fields(v)[-1]),r0=blocknorm(g,M.n),delta_Q0=float(dz[M.n]),r1=blocknorm(M.fold_system(X+dz,ell,False),M.n),Q_fold=f['P'],d_fold_mm=f['d']*1000,N_fold=f['N'],iters=f['iters'],residuo=f['residual'],tau=f['tau'],gamma=f['gamma'],sigma2=f['sigma_2'],Q_fino=F['P'],adjunto=adj_diag(gg,JJ,Mf.jacobian(vt),-Mf.g,Mf.n),delta=F['P']-f['P'],etaR=etaR,etaA=etaA)
assert abs(B['adjunto']['etaA']-B['adjunto']['newton_param'])<1e-12
assert abs(V['adjunto']['etaA']-V['adjunto']['newton_param'])<1e-10
print(json.dumps(dict(Bratu=B,Viga=V),indent=2))
