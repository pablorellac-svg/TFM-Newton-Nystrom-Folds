#!/usr/bin/env python3
"""Auditoría independiente del orden PI2 y del fold de Bratu.
Fuente de la definición PI2: TFM_Matematico_R4_Cuadratura_Control.pdf.
No utiliza el código original de R4; el fold se inicia sin referencia analítica.
"""
import time,csv
import numpy as np
from scipy.optimize import root, brentq
from scipy.linalg import svdvals


def matriz_pi2(n):
    assert n >= 3 and n % 2 == 1
    x=np.linspace(0.,1.,n)
    h=1/(n-1)
    K=np.zeros((n,n))
    ab=np.array([-1/np.sqrt(3),1/np.sqrt(3)])
    for k in range((n-1)//2):
        a=x[2*k]; m=x[2*k+1]; b=x[2*k+2]
        edge=np.clip(x,a,b)
        # Split analytically at s=x, then Gauss(2) in the two affine branches
        left_mid=(a+edge)/2
        left_hw=(edge-a)/2
        right_mid=(edge+b)/2
        right_hw=(b-edge)/2
        l=left_mid[:,None]+left_hw[:,None]*ab
        r=right_mid[:,None]+right_hw[:,None]*ab
        t_l=(l-m)/h
        t_r=(r-m)/h
        L_l=np.stack((.5*t_l*(t_l-1), 1-t_l*t_l, .5*t_l*(t_l+1)),axis=2)
        L_r=np.stack((.5*t_r*(t_r-1), 1-t_r*t_r, .5*t_r*(t_r+1)),axis=2)
        GL=(1-x[:,None])*l
        GR=x[:,None]*(1-r)
        matrix=((left_hw[:,None,None]*GL[:,:,None]*L_l).sum(axis=1)
            +(right_hw[:,None,None]*GR[:,:,None]*L_r).sum(axis=1))
        K[:,2*k:2*k+3]+=matrix
    return x,K


def system_and_jac(z,K):
    n=K.shape[0]; u=z[:n]; phi=z[n:2*n]; lam=z[-1]
    E=np.exp(u)
    M=K*E[None,:]
    A=np.eye(n)-lam*M
    F=u-lam*(K@E)
    G=np.empty(2*n+1)
    G[:n]=F
    G[n:2*n]=A@phi
    G[-1]=phi[n//2]-1
    B=-lam*(M*phi[None,:]); b=-(K@E); d=-(M@phi)
    J=np.zeros((2*n+1,2*n+1))
    J[:n,:n]=A; J[:n,-1]=b
    J[n:2*n,:n]=B; J[n:2*n,n:2*n]=A; J[n:2*n,-1]=d
    J[-1,n+n//2]=1
    return G,J,A


def solve_for_n(n, reference):
    ts=time.perf_counter()
    x,K=matriz_pi2(n)
    moment=[float(np.max(np.abs(K@(x**k)-r))) for k,r in [
       (0, x*(1-x)/2), (1, (x-x**3)/6), (2, (x-x**4)/12)]]
    u=1.1*np.sin(np.pi*x); phi=np.sin(np.pi*x); lam=3.5
    z0=np.r_[u,phi,lam]
    # supplies exact analytic jacobian; starts from generic trigonometric profile
    sol=root(lambda z: system_and_jac(z,K)[0],z0,jac=lambda z: system_and_jac(z,K)[1],method='hybr',options={'xtol':1e-12, 'maxfev':400})
    z=sol.x; G,J,A=system_and_jac(z,K)
    err=float(abs(z[-1]-reference))
    return dict(n=n,h=1/(n-1),lambda_fold=float(z[-1]),error=err,
                res_inf=float(np.max(abs(G))),
                moment_0=moment[0],moment_1=moment[1],moment_2=moment[2],
                status=bool(sol.success),message=str(sol.message),elapsed=time.perf_counter()-ts,
                u_mid=float(z[n//2]), jac_condition_min=float(svdvals(A)[-1]))

if __name__=='__main__':
    a_star=brentq(lambda a:a/2*np.tanh(a/2)-1, 2,3,xtol=1e-14)
    reference=2*a_star*a_star/np.cosh(a_star/2)**2
    print('Referencia analítica:',f'{reference:.15f}',flush=True)
    data=[]
    for n in [11,21,41,81,161,321]:
        out=solve_for_n(n,reference)
        out['p_est']=float('nan') if len(data)==0 else np.log2(data[-1]['error']/out['error'])
        data.append(out)
        print(n, 'lambda',f"{out['lambda_fold']:.14f}",'error',f"{out['error']:.4e}",'p',f"{out['p_est']:.6f}",'res',f"{out['res_inf']:.1e}",'mom',f"{max(out['moment_0'],out['moment_1'],out['moment_2']):.2e}",'status',out['status'],'t',f"{out['elapsed']:.2f}s",flush=True)
    with open('verificacion_PI2_Bratu_independiente.csv','w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(data[0].keys()))
        writer.writeheader();writer.writerows(data)
