"""Campana de la viga inicialmente recta: bifurcacion vs fold y Nyström/adjuntos."""
from __future__ import annotations
import csv,json
from pathlib import Path
import numpy as np
from modelo_recta import ModeloRecta,ParamViga,referencia_modal
from referencia_espectral_recta import fold_espectral
from scipy.interpolate import CubicSpline
from scipy.linalg import solve
BASE=Path(__file__).resolve().parent
OUT=BASE/'resultados'
OUT.mkdir(exist_ok=True)

def writecsv(filename,rows):
    with open(OUT/filename,'w',encoding='utf8',newline='') as f:
        wr=csv.DictWriter(f,fieldnames=list(rows[0]))
        wr.writeheader();wr.writerows(rows)

def transfer(M0,M1,z):
    return CubicSpline(np.r_[0.,M0.x,M0.par.L],np.r_[0.,z,0.],bc_type='natural')(M1.x)

def estimador(M0,f0,M1):
    v=transfer(M0,M1,f0['v']);Q=f0['P']
    J=M1.jacobian(v);U,s,Vt=np.linalg.svd(J,full_matrices=False)
    psi=U[:,-1]
    etaR=-psi@M1.residual(v,Q)/(psi@(-M1.g))
    phi=transfer(M0,M1,f0['phi'])
    ell=M1.mode();ell=ell/(ell@ell)
    phi=phi/(ell@phi)
    G,A=M1.fold_system(np.r_[v,Q,phi],ell,True)
    ej=np.zeros(2*M1.n+1);ej[M1.n]=1.
    adj=solve(A.T,ej,assume_a='gen',check_finite=False)
    return float(etaR),float(-adj@G),float(np.linalg.norm(G,np.inf))

def main():
    p=ParamViga()
    ref=fold_espectral(p,nharm=2047)
    modal=referencia_modal(p)
    print('Reference spectral',ref, 'single mode',modal,flush=True)
    sen=[]
    for rho in (0.,.8,1.,1.02,1.05,1.1,1.2,1.5):
        pp=ParamViga(rho=rho)
        refrow=referencia_modal(pp)
        sr={'rho':rho,'Delta_mm':1000*pp.Delta,'N0_kN':pp.N0,'Pcr_kN':pp.Pcr,
            'fold_en_modelo_modal':refrow['hay_fold'], 'Q_fold_modal_kN':refrow['Q_fold'] if refrow['hay_fold'] else '',
            'w_fold_modal_mm':1000*refrow['a_fold'] if refrow['hay_fold'] else ''}
        if 1<rho<1.6:
            full=fold_espectral(pp,nharm=1023)
            sr.update({'Q_fold_espectral_kN':full['Q_kN'],'w_fold_espectral_mm':1000*full['d_m']})
        else:sr.update({'Q_fold_espectral_kN':'','w_fold_espectral_mm':''})
        sen.append(sr)
    writecsv('estudio_compresion.csv',sen)
    levels=[2,4,8,16,32,64,128,256]
    records=[]; samples={}
    for m in levels:
        model=ModeloRecta(m=m,par=p)
        f=model.solve_fold()
        samples[m]=(model,f)
        records.append({'m':m,'n':model.n,'Q_kN':f['P'],'w_mid_m':f['d'],'axial_N_kN':f['N'],
                        'error_vs_espectral_kN':f['P']-ref['Q_kN'],
                        'residual_aug':f['residual'],'sigma_min':f['sigma_min'],'sigma_2':f['sigma_2'],
                        'tau':f['tau'],'gamma':f['gamma']})
        print('Nyström',model.n,'Q',f['P'],'error',f['P']-ref['Q_kN'], 'res',f['residual'],flush=True)
    for i,r in enumerate(records):
        r['orden_observado']=float(np.log2(abs(records[i-1]['error_vs_espectral_kN']/r['error_vs_espectral_kN']))) if i>0 else ''
    writecsv('convergencia.csv',records)
    erows=[]
    for ma,mb in zip(levels[:-1],levels[1:]):
        Mc,fc=samples[ma];Mf,ff=samples[mb]
        etaR,etaA,rr=estimador(Mc,fc,Mf)
        delta=ff['P']-fc['P']
        erows.append({'m_origen':ma,'m_destino':mb,'n_origen':Mc.n,'n_destino':Mf.n,
                      'correccion_real_kN':delta,'estimador_reducido_kN':etaR,
                      'estimador_aumentado_kN':etaA,'efectividad_reducido':etaR/delta,
                      'efectividad_aumentado':etaA/delta,'residual_transfer_aug':rr})
        print('Adj',Mc.n,'to',Mf.n,'dQ',delta,'IR',etaR/delta,'IA',etaA/delta,flush=True)
    writecsv('estimadores.csv',erows)
    tests=[]
    for tol in (1.,.3,.1,.03,.01,.003,.001,.0003):
        status='LIMITE'; acc=None
        for e in erows:
            E=1.25*max(abs(e['estimador_reducido_kN']),abs(e['estimador_aumentado_kN']))
            if E<=tol:
                status='ACEPTAR'; acc=e['n_origen'];break
        tests.append({'tol_kN':tol,'decision':status,'n_aceptado':acc or '',
                      'tipo':'Diferencia entre niveles; NO cota garantizada al continuo'})
    writecsv('controlador.csv',tests)
    summary={'formulacion':'Viga inicialmente recta con acortamiento axial impuesto y fuerza lateral central',
        'hipotesis':'Euler-Bernoulli; von Karman; E lineal; articulaciones flexion y desplazamiento axial retenido; sin imperfeccion inicial',
        'parametros':{'L_m':p.L,'E_kN_m2':p.E,'b_m':p.b,'h_m':p.h,'A_m2':p.A,'I_m4':p.I,
                      'Pcr_Euler_kN':p.Pcr,'rho_N0_sobre_Pcr':p.rho,'compresion_inicial_kN':p.N0,
                      'acortamiento_critico_mm':1000*p.Delta_cr,'acortamiento_impuesto_mm':1000*p.Delta},
        'modelo_mono_modo':modal,'fold_referencia_espectral':ref,
        'fold_nystrom_finito':records[-1],
        'limitaciones':['El modelo recto perfecto presenta bifurcacion axial de Euler, no fold simple bajo sola carga axial',
         'El snap bajo carga transversal requiere seleccionar una rama pandeada de equilibrio tras Delta>Delta_cr',
         'El snap no constituye prueba de respuesta dinamica del salto',
         'Von Karman es aproximacion de pendientes moderadas, no elastica exacta grandes rotaciones',
         'El modelo presupone acortamiento impuesto; compresion axial bajo fuerza muerta es otro problema',
         'No existe calibracion experimental; estimadores adjuntos no constituyen cotas del continuo']}
    (OUT/'resumen.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2),encoding='utf8')
    return samples,records,erows,sen,ref

if __name__=='__main__':main()
