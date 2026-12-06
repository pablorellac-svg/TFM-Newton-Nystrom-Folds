"""Comparación independiente de las ecuaciones (8)-(10) Chen-Hung y R7.
Python 3, numpy, scipy. No modifica los programas originales R4/R7.
"""
from math import pi, sqrt, tan, cos
from pathlib import Path
import csv
import numpy as np
from scipy.optimize import brentq
L, EI, EA, e = 4., 500., 600000., 1.2
r=sqrt(EI/EA); P1=EI*pi*pi/L**2; P0=e*P1
scale=pi**4*EI*r/(2*L**3)
def modal(m):
    j=np.arange(1,2*m,2,dtype=float)
    def S(p): return np.sum(1/(j*j*(j*j-p)**2))
    def Sp(p): return np.sum(2/(j*j*(j*j-p)**3))
    p=brentq(lambda p:S(p)+(e-p)*Sp(p),1+1e-10,e-1e-10,xtol=1e-14)
    q=2*sqrt((e-p)/S(p))
    return p,q,q*scale,1000*r*q*np.sum(1/(j*j*(p-j*j)))
def trig():
    def P(a): return 4*EI*a*a/L**2
    def D(a): return 1+.5/cos(a)**2-1.5*tan(a)/a
    def dD(a): return tan(a)/cos(a)**2-1.5*(1/(a*cos(a)**2)-tan(a)/a**2)
    a=brentq(lambda a:4/a-2*P(a)/(a*(P0-P(a)))-dD(a)/D(a),pi/2+1e-7,pi/2*sqrt(e)-1e-7,xtol=1e-14)
    p=P(a); q=sqrt(8*p*p*(P0-p)/(EA*D(a)))
    y=-1000*q/(2*p)*(tan(a)/(2*a/L)-L/2)
    return p/P1,q/scale,q,y
if __name__=='__main__':
    rows=[(f'modal_{m}',*modal(m)) for m in (1,2,4,8,32,256,4096)]
    rows.append(('trigonometrica',*trig()))
    assert abs(rows[-1][3]-rows[-2][3])<1e-12
    assert abs(rows[-1][4]-rows[-2][4])<1e-8
    with (Path(__file__).parent/'comparacion.csv').open('w',newline='') as f:
        writer=csv.writer(f); writer.writerow(['metodo','p_adim','Q_adim','Q_kN','y_centro_mm']);writer.writerows(rows)
    for row in rows: print(*row)
