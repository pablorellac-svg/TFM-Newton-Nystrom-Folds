"""Graficas de resultados verificados en archivos CSV."""
from pathlib import Path
import csv,json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from modelo_recta import ParamViga
P=Path(__file__).resolve().parent
F=P/'figuras'
D=P/'resultados'
F.mkdir(exist_ok=True)

def data(f):
 with open(D/f,encoding='utf8',newline='') as fd:return list(csv.DictReader(fd))

# 1: axial compression response and fold appearance
fig,ax=plt.subplots(figsize=(8,4.4))
s=np.linspace(-.04,.04,801)
for rho in (0,.8,1,1.2):
 p=ParamViga(rho=rho)
 q=p.klin*s+p.kcubic*s**3
 ax.plot(s*1e3,q,label=rf'$N_0/N_{{cr}}={rho:g}$',lw=1.8)
p=ParamViga();ax.scatter([-p.afold*1000,p.afold*1000],[p.Qfold,-p.Qfold],marker='o',s=45,zorder=4,label='Puntos límite del modelo reducido')
ax.set(xlabel='Flecha central d (mm)',ylabel='Fuerza lateral Q (kN)',title='Viga recta: efecto de la precompresión axial')
ax.axhline(0,lw=.7,color='.65');ax.axvline(0,lw=.7,color='.65');ax.legend(loc='upper left',fontsize=8);ax.grid(alpha=.2)
fig.tight_layout();fig.savefig(F/'familia_precompresion.png',dpi=180);fig.savefig(F/'familia_precompresion.pdf');plt.close(fig)

# 2: pseudoarc plus critical points and modal reference
tr=data('trayectoria_pseudoarco.csv')
x=np.array([float(z['d_mm']) for z in tr]);y=np.array([float(z['Q_kN']) for z in tr])
fig,ax=plt.subplots(figsize=(8,4.5))
ax.plot(x,y,label='Continuación pseudo-arco (Nyström, 32 nodos)',lw=2)
ax.plot([-p.afold*1000,p.afold*1000],[p.Qfold,-p.Qfold],'o',label='Folds analíticos: modelo de un modo')
ax.axhline(0,color='.65',lw=.8)
ax.set(xlabel='Desplazamiento central d (mm)',ylabel='Fuerza lateral Q (kN)',title='Snap-through de una viga inicialmente recta')
ax.legend(loc='upper left',fontsize=8);ax.grid(alpha=.2);fig.tight_layout();fig.savefig(F/'trayectoria_recta.png',dpi=180);fig.savefig(F/'trayectoria_recta.pdf');plt.close(fig)

# 3 error compared to independent spectral reference
cv=data('convergencia.csv');n=np.array([int(z['n']) for z in cv]);e=np.abs(np.array([float(z['error_vs_espectral_kN']) for z in cv]))
fig,ax=plt.subplots(figsize=(7,4.4))
ax.loglog(n,e,'o-',label='Nyström vs. referencia espectral')
ax.loglog(n,e[-1]*(n[-1]/n)**2,'--',label='Pendiente de orden 2')
ax.set(xlabel='Número de nodos Nyström',ylabel='Error absoluto de Q crítico (kN)',title='Convergencia del parámetro crítico')
ax.legend(fontsize=9);ax.grid(which='both',alpha=.2);fig.tight_layout();fig.savefig(F/'convergencia_recta.png',dpi=180);fig.savefig(F/'convergencia_recta.pdf');plt.close(fig)

# 4 dual estimator effectiveness
ar=data('estimadores.csv');nr=np.array([int(z['n_origen']) for z in ar]);r=np.array([float(z['efectividad_reducido']) for z in ar]);a=np.array([float(z['efectividad_aumentado']) for z in ar]);
fig,ax=plt.subplots(figsize=(7,4.4))
ax.semilogx(nr,r,'o-',label='Adjunto reducido')
ax.semilogx(nr,a,'s-',label='Adjunto aumentado')
ax.axhline(1.,linestyle='--',color='.5',linewidth=1)
ax.set(xlabel='Nodos del nivel de origen',ylabel='Índice de efectividad',title='Estimación entre discretizaciones del fold')
ax.grid(alpha=.2);ax.legend();fig.tight_layout();fig.savefig(F/'efectividad_recta.png',dpi=180);fig.savefig(F/'efectividad_recta.pdf');plt.close(fig)
print('Figuras creadas')
