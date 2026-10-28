"""Pseudo-arclength de la viga recta, inicializada sobre la rama pandeada negativa."""
from __future__ import annotations
import csv
import numpy as np
from scipy.linalg import solve
from modelo_recta import ModeloRecta,ParamViga

def seguimiento(m,ndest=155):
    p=m.par
    sv=p.a_buckle*p.k**2
    sq=p.Qfold
    first=[]
    for d in (-.030,-.029):
        v0=d*p.k**2*np.sin(p.k*m.x)
        P0=p.klin*d+p.kcubic*d**3
        v,q,_,_=m.solve_at_d(d,v0,P0)
        first.append((v/sv,q/sq))
    rows=[]
    for j,(v,q) in enumerate(first):
        rows.append({'step':j,'d_mm':float(1000*m.c@(v*sv)),'Q_kN':float(q*sq),
                     'N_kN':float(m.fields(v*sv)[-1]),'ds':0.})
    prev_v,prev_q=first[0]
    cur_v,cur_q=first[1]
    h=.045
    Fscale=m.EI*sv
    for j in range(2,ndest):
        tv=cur_v-prev_v;tq=cur_q-prev_q
        nn=np.sqrt(np.dot(m.wt,tv*tv)/p.L +tq*tq)
        tv/=nn;tq/=nn
        worked=False
        for fail in range(12):
            predv=cur_v+h*tv;predq=cur_q+h*tq
            v,q=predv.copy(),predq
            for k in range(20):
                rr=np.r_[m.residual(v*sv,q*sq)/Fscale, np.dot(m.wt*tv,v-predv)/p.L+tq*(q-predq)]
                if np.linalg.norm(rr,np.inf)<3e-11:
                    worked=True;break
                J=m.jacobian(v*sv)
                A=np.zeros((m.n+1,m.n+1))
                A[:m.n,:m.n]=J*sv/Fscale
                A[:m.n,-1]=-m.g*sq/Fscale
                A[-1,:m.n]=m.wt*tv/p.L
                A[-1,-1]=tq
                z=solve(A,-rr,assume_a='gen',check_finite=False)
                v+=z[:-1];q+=z[-1]
            if worked:break
            h*=.5
        if not worked:raise RuntimeError(f'pseudoarc fails step={j}')
        prev_v,prev_q=cur_v,cur_q
        cur_v,cur_q=v,q
        d=1000*m.c@(v*sv)
        rows.append({'step':j,'d_mm':float(d),'Q_kN':float(q*sq),
                     'N_kN':float(m.fields(v*sv)[-1]),'ds':float(h)})
        h=min(.065,h*1.13)
        if d>38:break
    return rows

if __name__=='__main__':
 from pathlib import Path
 m=ModeloRecta(16)
 rows=seguimiento(m)
 print('N points',len(rows),'d min max',rows[0]['d_mm'],rows[-1]['d_mm'],'Qrange',min(r['Q_kN'] for r in rows),max(r['Q_kN'] for r in rows))
 with open(Path(__file__).parent/'resultados'/'trayectoria_pseudoarco.csv','w',newline='') as f:
  writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
