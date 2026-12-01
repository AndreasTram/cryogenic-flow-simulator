"""Reduced order homogeneous equilibrium model; SI units internally."""
from dataclasses import dataclass
from functools import lru_cache
import numpy as np
import pandas as pd
from scipy.optimize import brentq
from CoolProp.CoolProp import PropsSI

@dataclass
class Config:
    pin: float=3e5
    pout: float=1e5
    sub: float=1.
    D: float=.01
    L: float=5.
    wall: float=.001
    ins: float=.02
    kw: float=15.
    ki: float=.025
    rho_w: float=8000.
    cp_w: float=450.
    rough: float=1e-6
    ambient: float=293.15
    ho: float=10.
    hi: float=150.
    initial: float=293.15
    n: int=20
    duration: float=120.
    dt: float=2.
    fluid: str='ParaHydrogen'

@lru_cache(maxsize=4096)
def sat(p,fluid):
    return tuple(PropsSI(k,'P',p,'Q',q,fluid) for k,q in [('T',0),('H',0),('H',1),('D',0),('D',1),('V',0),('V',1)])

def state(p,h,fluid):
    t,hl,hg,rl,rg,ml,mg=sat(p,fluid)
    x=np.clip((h-hl)/(hg-hl),0.,1.)
    if hl<=h<=hg:
        return t,float(x),1/((1-x)/rl+x/rg),1/((1-x)/ml+x/mg),rl,rg
    t,r,mu=(PropsSI(k,'P',p,'H',h,fluid) for k in ['T','D','V'])
    return t,float(x),r,mu,r if x==0 else rl,r if x==1 else rg

class Model:
    def __init__(self,c):
        self.c=c
        if not PropsSI('ptriple',c.fluid)<c.pout<c.pin<PropsSI('pcrit',c.fluid): raise ValueError('Require triple pressure < outlet < tank < critical pressure.')
        if min(c.D,c.L,c.wall,c.kw,c.ki,c.rho_w,c.cp_w,c.ho,c.hi,c.dt,c.duration)<=0 or min(c.ins,c.rough,c.sub)<0 or c.n<2: raise ValueError('Invalid geometry or thermal parameters.')
        self.A=np.pi*c.D**2/4; self.dx=c.L/c.n
        r=c.D/2; rw=r+c.wall; ri=rw+c.ins
        self.Ri=1/(c.hi*2*np.pi*r*self.dx)+np.log(rw/r)/(4*np.pi*c.kw*self.dx)
        self.Ro=np.log(rw/r)/(4*np.pi*c.kw*self.dx)+np.log(ri/rw)/(2*np.pi*c.ki*self.dx)+1/(c.ho*2*np.pi*ri*self.dx)
        self.C=c.rho_w*c.cp_w*np.pi*(rw**2-r**2)*self.dx
        ts,hl,*_=sat(c.pin,c.fluid)
        self.tin=ts-c.sub
        if self.tin<=PropsSI('Ttriple',c.fluid): raise ValueError('Inlet below triple temperature.')
        self.hin=hl if c.sub==0 else PropsSI('H','P',c.pin,'T',self.tin,c.fluid)
        if min(c.ambient,c.initial)<=PropsSI('Ttriple',c.fluid): raise ValueError('Ambient and initial wall temperature must exceed fluid triple temperature.')
        self.p=np.linspace(c.pin,c.pout,c.n+1)
    def profile(self,m,wall=None):
        c=self.c; G=m/self.A; h=self.hin; rows=[]; losses=0.; prev=state(c.pin,h,c.fluid)
        for i in range(c.n):
            p=(self.p[i]+self.p[i+1])/2
            # Implicit cell energy balance evaluated at outlet enthalpy and midpoint pressure.
            R=self.Ri+self.Ro if wall is None else self.Ri
            source=c.ambient if wall is None else wall[i]
            def residual(h2): return m*(h2-h)-(source-state(p,h2,c.fluid)[0])/R
            # Bound enthalpy by inlet and thermal equilibrium with the source.
            ts,hl,hg,*_=sat(p,c.fluid)
            if abs(source-ts)<1e-4: heq=hg if source>=ts else hl
            else: heq=PropsSI('H','P',p,'T',source,c.fluid)
            lo,hi=sorted([h,heq]); h2=lo if hi-lo<1e-8 else brentq(residual,lo,hi,xtol=1e-4)
            q=m*(h2-h); h=h2
            t,x,rho,mu,rl,rg=state(self.p[i+1],h,c.fluid)
            rm=2/(1/prev[2]+1/rho); re=G*c.D/mu
            f=64/re if re<2300 else .25/np.log10(c.rough/(3.7*c.D)+5.74/re**.9)**2
            losses+=f*self.dx/c.D*G**2/(2*rm)+G**2*(1/rho-1/prev[2]); prev=(t,x,rho,mu,rl,rg)
            tw=t+q*self.Ri if wall is None else wall[i]
            rows.append(dict(fluid=c.fluid,z_m=(i+1)*self.dx,p_bar=self.p[i+1]/1e5,T_K=t,wall_K=tw,x_gas=x,x_liquid=1-x,mdot_kg_s=m,liquid_kg_s=m*(1-x),gas_kg_s=m*x,liquid_L_s=1000*m*(1-x)/rl,gas_L_s=1000*m*x/rg,Q_W=q,h_J_kg=h,rho_kg_m3=rho))
        return losses,pd.DataFrame(rows)
    def solve(self,wall=None):
        target=self.c.pin-self.c.pout
        def residual(m): return self.profile(m,wall)[0]-target
        lo=1e-8; hi=self.A*100
        for _ in range(25):
            if residual(hi)>0: break
            hi*=2
        else: raise ValueError('No bracketed hydraulic solution.')
        if residual(lo)>=0: raise ValueError('No positive-flow solution.')
        m=brentq(residual,lo,hi,xtol=1e-10)
        _,df=self.profile(m,wall)
        df['total_L_s']=df.liquid_L_s+df.gas_L_s
        return df
    def transient(self):
        c=self.c; wall=np.full(c.n,c.initial); t=0.; out=[]; walls=[]
        cumulative=0.
        while True:
            df=self.solve(wall); row=df.iloc[-1].to_dict(); row.update(time_s=t,wall_min_K=wall.min(),wall_max_K=wall.max(),gas_total_kg=cumulative); out.append(row)
            walls.append(wall.copy())
            if t>=c.duration-1e-9: break
            dt=min(c.dt,c.duration-t,.3*self.C/(1/self.Ri+1/self.Ro))
            wall+=dt*((c.ambient-wall)/self.Ro-df.Q_W.to_numpy())/self.C
            cumulative+=dt*row['gas_kg_s']; t+=dt
        return pd.DataFrame(out),pd.DataFrame(walls,index=[r['time_s'] for r in out],columns=[f'{z:.3f} m' for z in np.arange(1,c.n+1)*self.dx])
