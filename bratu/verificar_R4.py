"""R4 Bratu: integración por producto cuadrática y controlador global asintótico.
El controlador no recibe la solución exacta. La referencia se usa sólo al auditar.
"""
from pathlib import Path
from time import perf_counter
import csv, json, math, platform, hashlib
import numpy as np
import scipy
from scipy.optimize import root, brentq
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
BASE=Path(__file__).resolve().parent
OUT=BASE/'resultados';OUT.mkdir(exist_ok=True)
FIG=BASE/'figuras';FIG.mkdir(exist_ok=True)
LEVELS=[11,21,41,81,161,321]

def green(x,s):
    return np.minimum(x[:,None],s)*(1-np.maximum(x[:,None],s))

def matrix(x,n,method):
    nodes=np.linspace(0.,1.,n);h=1/(n-1)
    if method=='SG':
        w=np.ones(n);w[1:-1:2]=4;w[2:-1:2]=2;w*=h/3
        return green(x,nodes)*w
    # P2 interpolation on panels [x_2k,x_2k+2]. G times each basis
    # has degree <=3 on each branch. Two-point Gauss is exact there.
    W=np.zeros((len(x),n));t0=1/np.sqrt(3)
    for j in range(0,n-2,2):
        left=nodes[j];right=nodes[j+2];mid=nodes[j+1]
        cut=np.clip(x,left,right)
        for lo,hi in [(np.full(len(x),left),cut),(cut,np.full(len(x),right))]:
            center=(lo+hi)/2;radius=(hi-lo)/2
            for t in [-t0,t0]:
                s=center+radius*t;r=(s-mid)/h
                basis=np.stack([r*(r-1)/2,1-r*r,r*(r+1)/2],axis=1)
                g=np.minimum(x,s)*(1-np.maximum(x,s))
                W[:,j:j+3]+=(radius*g)[:,None]*basis
    return W

def augmented(z,K):
    n=len(K);u,ph,la=z[:n],z[n:2*n],z[-1];eu=np.exp(u)
    A=np.eye(n)-la*K*eu;b=-K@eu;B=-la*K*(eu*ph);c=-K@(eu*ph)
    ell=np.zeros(n);ell[n//2]=1
    g=np.r_[u+la*b,A@ph,ell@ph-1]
    J=np.block([[A,np.zeros((n,n)),b[:,None]],[B,A,c[:,None]],
                [np.zeros((1,n)),ell[None,:],np.zeros((1,1))]])
    return g,J,A,b

def solve_fold(n,method):
    tic=perf_counter();x=np.linspace(0,1,n);K=matrix(x,n,method);setup=perf_counter()-tic
    tic=perf_counter();z0=np.r_[1.1*np.sin(np.pi*x),np.sin(np.pi*x),3.5]
    sol=root(lambda z:augmented(z,K)[0],z0,jac=lambda z:augmented(z,K)[1],tol=1e-11)
    z=sol.x;g,J,A,b=augmented(z,K);solve_time=perf_counter()-tic
    assert np.max(abs(g))<3e-12
    U,s,V=np.linalg.svd(A);psi=U[:,-1];psi*=np.sign(psi[n//2]);psi/=np.linalg.norm(psi,1)
    gamma=psi@(-z[-1]*K@(np.exp(z[:n])*z[n:2*n]**2));tau=psi@b
    assert s[-1]<3e-12 and s[-2]>.1 and abs(tau)>.1 and abs(gamma)>.1
    q=np.zeros(2*n+1);q[-1]=1;p=np.linalg.solve(J.T,q)
    return dict(n=n,method=method,z=z,K=K,setup_seconds=setup,solve_seconds=solve_time,nfev=sol.nfev,
                residual=float(np.max(abs(g))),alg_indicator=float(np.linalg.norm(p,1)*np.max(abs(g))),
                tau=float(tau),gamma=float(gamma),sigma_penultima=float(s[-2]))

def estimate(coarse,fine):
    tic=perf_counter();n=coarse['n'];N=fine['n'];zh=coarse['z'];K=fine['K']
    T=matrix(np.linspace(0,1,N),n,coarse['method'])
    ph=zh[-1]*T@(np.exp(zh[:n])*zh[n:2*n]);norm=ph[N//2]
    zt=np.r_[zh[-1]*T@np.exp(zh[:n]),ph/norm,zh[-1]]
    g,J,A,b=augmented(zt,K);U,s,V=np.linalg.svd(A);psi=U[:,-1];psi/=np.linalg.norm(psi,1)
    q=np.zeros(2*N+1);q[-1]=1;p=np.linalg.solve(J.T,q)
    er=float(-psi@g[:N]/(psi@b));ea=float(-p@g)
    delta=float(fine['z'][-1]-zh[-1])
    return dict(method=coarse['method'],n=n,N=N,delta=delta,eta_R=er,eta_A=ea,
                I_R=er/delta,I_A=ea/delta,defecto_adjunto=float(np.linalg.norm(A.T@psi,1)),
                residual_adjunto=float(np.max(abs(J.T@p-q))),normalizacion_transferencia=float(norm),
                estimacion_seconds=perf_counter()-tic)

CACHE={};TRANS={}
def get_fold(n,method):
    key=(method,n)
    if key not in CACHE:CACHE[key]=solve_fold(n,method)
    return CACHE[key]
def get_estimate(n,N,method):
    key=(method,n,N)
    if key not in TRANS:TRANS[key]=estimate(get_fold(n,method),get_fold(N,method))
    return TRANS[key]

def controller(method,tol,levels=LEVELS):
    """Online decisions; no analytic solution or post-hoc error used here.
    Cached solves shared between tolerances; each decision sees only its prefix.
    Returns unextrapolated finest fold, never a corrected scalar without a state.
    """
    history=[];deltas=[];rates=[];pmodel={'SG':2,'PI2':4}[method]
    for k,n in enumerate(levels):
        fold=get_fold(n,method);eta_bound=None;rate=None;ready=False;reason='faltan_niveles'
        if k:
            tr=get_estimate(levels[k-1],n,method);delta=tr['delta'];deltas.append(delta)
            if len(deltas)>1 and abs(delta)>100*np.finfo(float).eps*max(1,abs(fold['z'][-1])):
                rate=math.log2(abs(deltas[-2]/delta));rates.append(rate)
            else: rates.append(None)
            if len(rates)>=2 and all(v is not None for v in rates[-2:]):
                same_sign=all(d*deltas[-1]>0 for d in deltas[-3:])
                rate_ok=all(abs(v-pmodel)<.5 for v in rates[-2:]) and abs(rates[-1]-rates[-2])<.25
                estim_ok=tr['eta_R']*delta>0 and tr['eta_A']*delta>0
                estim_ok=estim_ok and abs(tr['eta_R']-tr['eta_A'])<=.2*max(abs(tr['eta_R']),abs(tr['eta_A']))
                ready=same_sign and rate_ok and estim_ok
                if ready:
                    puse=min(rates[-2:]);eta_bound=1.25*max(abs(tr['eta_R']),abs(tr['eta_A']))/(2**puse-1)+fold['alg_indicator']
                    reason='refinar'
                else:reason='regimen_no_confirmado'
        accept=ready and eta_bound<=tol and fold['alg_indicator']<=.01*tol
        if accept:reason='aceptado_asintotico'
        history.append(dict(method=method,tolerancia=tol,n=n,p_observado=rate,indicador=eta_bound,
                            alg_indicator=fold['alg_indicator'],decision=reason))
        if accept:return fold,history
    history[-1]['decision']='limite_nodos_sin_aceptar'
    return fold,history

def csvwrite(name,rows):
    fields=list(dict.fromkeys(k for r in rows for k in r))
    with (OUT/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(rows)

if __name__=='__main__':
    # Polynomial moments at OFF-grid points test branch splitting and weights.
    rng=np.random.default_rng(41026);xx=np.r_[0,1,rng.uniform(0,1,57)];nn=11;nodes=np.linspace(0,1,nn)
    W=matrix(xx,nn,'PI2');moment_error=max(float(np.max(abs(W@nodes**k-(xx-xx**(k+2))/((k+1)*(k+2))))) for k in range(3))
    assert moment_error<2e-15
    K=matrix(nodes,nn,'PI2');z=np.r_[1.05*np.sin(np.pi*nodes),np.sin(np.pi*nodes),3.2];v=rng.normal(size=23);v/=max(abs(v));ep=1e-6
    fd=(augmented(z+ep*v,K)[0]-augmented(z-ep*v,K)[0])/(2*ep);jv=augmented(z,K)[1]@v
    jacerr=float(np.max(abs(fd-jv))/max(1,max(abs(jv))));assert jacerr<1e-8
    controls=[];traces=[]
    # Reference is deliberately evaluated after all controller decisions.
    for method in ['SG','PI2']:
        for tol in [1e-3,1e-5,1e-7,1e-9,1e-12]:
            fold,hist=controller(method,tol);traces.extend(hist)
            controls.append(dict(method=method,tolerancia=tol,n=fold['n'],lambda_n=float(fold['z'][-1]),
                                 indicador=hist[-1]['indicador'],decision=hist[-1]['decision'],
                                 dimension_aumentada=2*fold['n']+1))
    a=brentq(lambda a:a/2*np.tanh(a/2)-1,2,3,xtol=5e-15);exact=2*a*a/np.cosh(a/2)**2
    rows=[]
    for method in ['SG','PI2']:
        prev=None
        for n in LEVELS:
            f=get_fold(n,method);z=f['z'];x=np.linspace(0,1,n);err=abs(z[-1]-exact)
            row={k:v for k,v in f.items() if k not in ['z','K']}
            row.update(h=1/(n-1),lambda_n=float(z[-1]),error_lambda=float(err),orden_exacto=None if prev is None else math.log2(prev/err),
                       error_u_nodal=float(max(abs(z[:n]-2*np.log(np.cosh(a/2)/np.cosh(a*(x-.5)))))))
            rows.append(row);prev=err
            csvwrite(f'estado_{method}_n{n}.csv',[dict(x=float(t),u=float(u),phi=float(p)) for t,u,p in zip(x,z[:n],z[n:2*n])])
    transitions=[get_estimate(n,N,m) for m in ['SG','PI2'] for n,N in zip(LEVELS[:-1],LEVELS[1:])]
    for row in controls:
        row['error_real']=abs(row['lambda_n']-exact)
        row['cumple_real']=bool(row['error_real']<=row['tolerancia'])
        if row['decision']=='aceptado_asintotico':assert row['cumple_real']
    assert all(3.9<r['orden_exacto']<4.1 for r in rows if r['method']=='PI2' and r['n']>=41)
    # Rejecting is an explicit supported outcome, not a silently relaxed tolerance.
    assert controls[-1]['decision']=='limite_nodos_sin_aceptar'
    csvwrite('convergencia_R4.csv',rows);csvwrite('estimadores_R4.csv',transitions)
    csvwrite('controlador_R4.csv',controls);csvwrite('traza_controlador_R4.csv',traces)
    summary=dict(lambda_exacta=float(exact),error_momentos=moment_error,error_jacobiano=jacerr,controles_superados=True,
                 niveles=LEVELS,metodos=['SG: Simpson global','PI2: producto con interpolación cuadrática'],
                 seguridad=1.25,certificado=False,adaptacion='Global; duplicación de subintervalos; no selección local',
                 version=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__),
                 sha256_script=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
    (OUT/'resumen_R4.json').write_text(json.dumps(summary,indent=2,ensure_ascii=False))
    plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False})
    fig,axs=plt.subplots(1,2,figsize=(10,3.6),layout='constrained')
    for m,col,lab in [('SG','#D67520','Simpson global'),('PI2','#007A9F','Producto cuadrático')]:
        rr=[r for r in rows if r['method']==m];tt=[r for r in transitions if r['method']==m]
        axs[0].loglog([r['n'] for r in rr],[r['error_lambda'] for r in rr],'o-',color=col,label=lab)
        axs[1].loglog([r['n'] for r in tt],[max(abs(r['I_R']-1),1e-16) for r in tt],'o-',color=col,label=lab+' · reducido')
        axs[1].loglog([r['n'] for r in tt],[max(abs(r['I_A']-1),1e-16) for r in tt],'s--',color=col,label=lab+' · aumentado')
    axs[0].set(xlabel='Número de nodos',ylabel='Error absoluto de λ',title='Mismo problema y número de incógnitas')
    axs[1].set(xlabel='Nodos de la malla gruesa',ylabel='|Efectividad − 1|',title='Estimadores entre niveles')
    for ax in axs:ax.legend(fontsize=7)
    fig.savefig(FIG/'comparacion_R4.pdf');fig.savefig(FIG/'comparacion_R4.png',dpi=180)
    print(json.dumps(dict(resumen=summary,convergencia=rows,controlador=controls,estimadores_PI2=transitions[5:]),indent=2))
