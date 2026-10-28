"""Pruebas dirigidas de consistencia, singularidad, convergencia y equilibrio."""
import json,csv
from pathlib import Path
import numpy as np
from modelo_recta import ModeloRecta,ParamViga,referencia_modal
from referencia_espectral_recta import fold_espectral
R=Path(__file__).parent/'resultados'
checks={}
def chk(name,cond,detail=None):
 checks[name]={'passed':bool(cond),'detail':detail}
 if not cond:print('FAIL:',name,detail)

p=ParamViga()
chk('Inicialmente_recta',p.rho>1 and np.isfinite(p.Qfold))
chk('Umbral_Euler',abs(p.Pcr-p.E*p.I*p.k*p.k)<1e-9)
chk('Clasificacion_precritica',not referencia_modal(ParamViga(rho=.8))['hay_fold'])
chk('Clasificacion_bifurcacion',not referencia_modal(ParamViga(rho=1.))['hay_fold'])
chk('Clasificacion_postcritica',referencia_modal(p)['hay_fold'])

# Check modal gradient and fold simple analytically.
a=-p.afold
Q=lambda aa:p.klin*aa+p.kcubic*aa**3
D=lambda aa:p.klin+3*p.kcubic*aa*aa
D2=lambda aa:6*p.kcubic*aa
chk('Reduccion_modal_fold',abs(D(a))<1e-11 and abs(Q(a)-p.Qfold)<1e-10)
chk('Reduccion_modal_simple',D2(a)<0)
chk('Elasticidad_material',p.E*p.I>0 and p.E*p.A>0)

model=ModeloRecta(m=8)
f=model.solve_fold()
chk('Green_ponderado_simetrico',np.linalg.norm(model.wt[:,None]*model.K-(model.wt[:,None]*model.K).T,np.inf)<1e-12)
chk('Moore_Spence_residuo',f['residual']<1e-9,f['residual'])
chk('Modo_singular',f['sigma_min']<1e-6 and f['sigma_2']>1e-3,(f['sigma_min'],f['sigma_2']))
chk('Transversalidad_gamma',abs(f['tau'])>1e-6 and abs(f['gamma'])>1e-6)
chk('Conservacion_axial',abs(f['N']+p.N0-p.E*p.A/(2*p.L)*np.dot(model.wt*f['v'],model.K@f['v']))<1e-8)

v=f['v'];phi=f['phi']
dv=np.cos(np.arange(model.n)*1.713)*np.linalg.norm(v)/np.sqrt(model.n)
eps=3e-6
fd=(model.residual(v+eps*dv,f['P'])-model.residual(v-eps*dv,f['P']))/(2*eps)
rr=model.jacobian(v)@dv
errJ=np.linalg.norm(fd-rr,np.inf)/(1+np.linalg.norm(rr,np.inf))
chk('Jacobiano_diferencias_finitas',errJ<1e-7,errJ)
fdH=(model.jacobian(v+eps*dv)@phi-model.jacobian(v-eps*dv)@phi)/(2*eps)
rrH=model.hessian_phi(v,phi)@dv
errH=np.linalg.norm(fdH-rrH,np.inf)/(1+np.linalg.norm(rrH,np.inf))
chk('Hessiano_direccional_diferencias_finitas',errH<2e-7,errH)

spec=fold_espectral(p,nharm=2047)
chk('Espectral_vs_modal',abs(spec['Q_kN']-p.Qfold)<2e-5)
with open(R/'convergencia.csv') as g: conv=list(csv.DictReader(g))
with open(R/'estimadores.csv') as g: adj=list(csv.DictReader(g))
ref_errors=np.array([abs(float(x['error_vs_espectral_kN'])) for x in conv])
chk('Error_Nystrom_decreciente',np.all(np.diff(ref_errors)<0))
chk('Convergencia_ultimo_nivel',ref_errors[-1]<3e-5,float(ref_errors[-1]))
chk('Orden_observado_dos',abs(float(conv[-1]['orden_observado'])-2)<.03)
chk('Efectividad_R',abs(float(adj[-1]['efectividad_reducido'])-1)<1e-4)
chk('Efectividad_A',abs(float(adj[-1]['efectividad_aumentado'])-1)<1e-4)
with open(R/'trayectoria_pseudoarco.csv') as g: tr=list(csv.DictReader(g))
loads=np.array([float(x['Q_kN']) for x in tr]);d=np.array([float(x['d_mm']) for x in tr])
chk('Pseudoarco_sobrepasa_ambos_folds',loads.max()>.74 and loads.min()<-.74 and d.min()<-25 and d.max()>25)

out={'checks':checks,'passed':sum(x['passed'] for x in checks.values()),'failed':sum(not x['passed'] for x in checks.values())}
(R/'verificacion.json').write_text(json.dumps(out,ensure_ascii=False,indent=2),encoding='utf8')
print(out['passed'],'OK;',out['failed'],'FAILED', 'Jac error',errJ,'H err',errH)
if out['failed']:raise SystemExit(1)
