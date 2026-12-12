"""AMO08 pilot: discrete margin recovery and independent sampled replay, not certified continuum feasibility."""
from AMO07_discrete_global import setup
import numpy as np
from scipy.linalg import solve_banded
from scipy.integrate import solve_ivp
import csv
from pathlib import Path

def step(n,dt,e):
 d=dt*n*n; ab=np.zeros((3,n+1)); ab[1]=1+2*d-e*dt; ab[0,1:]=-d; ab[2,:-1]=-d; ab[0,1]=-2*d; ab[2,-2]=-2*d
 z0=np.zeros(n+1);z0[-1]=1;z=solve_banded((1,1),ab,z0); beta=2*dt*n
 return lambda u:solve_banded((1,1),ab,u),lambda y,b:y-z*(beta*b*y[-1]/(1+beta*b*z[-1])),lambda y,s:(y[-1]/s-1)/(beta*z[-1])

def run(kind,b1,b2,R,n,dt,e):
 u,A,D=setup(n,b1,kind);L=A+b1*D; base0,at0,_=step(n,dt,0);base,at,hold=step(n,dt,e);bs=[b1];wait=0
 while np.min(-(L@u)/u)<2*e-1e-10:
  u=at0(base0(u),b1);bs.append(b1);wait+=1
  if wait>100000:raise RuntimeError('wait')
 while bs[-1]>b2+1e-11:
  b=bs[-1];y=base(u);bn=max(b2,b-R*dt,hold(y,u[-1]));
  if bn>b+1e-8:raise RuntimeError(('infeasible',bn,b))
  bn=min(b,bn);u=at(y,bn);bs.append(bn)
  if len(bs)>100000:raise RuntimeError('steps')
 t=dt*np.arange(len(bs));bs=np.array(bs);nr=2*n;ur,Ar,Dr=setup(nr,b1,kind);end=t[-1]+.05
 def B(s):return np.interp(s,t,bs)
 sol=solve_ivp(lambda s,y:(Ar+B(s)*Dr)@y,[0,end],ur,method='BDF',jac=lambda s,y:Ar+B(s)*Dr,rtol=2e-9,atol=2e-11,max_step=dt/3,dense_output=True)
 tt=np.unique(np.r_[np.linspace(0,end,int(end/dt*8)+1),t]);uu=sol.sol(tt);surf=uu[-1];q=-(2*nr**2*(uu[-2]-uu[-1])-2*nr*np.interp(tt,t,bs)*surf)/surf
 active=(tt>=wait*dt+dt/10)&(tt<=t[-1]);after=tt>=t[-1];rise=np.max(surf-np.minimum.accumulate(surf));return dict(kind=kind,n=n,dt=dt,epsilon=e,wait=wait*dt,T=t[-1],min_q_active=np.min(q[active]),min_q_after=np.min(q[after]),max_drawup=rise,max_abs_rate=np.max(-np.diff(bs)/dt),success=sol.success)

if __name__=='__main__':
 rows=[];b=17/(9*(np.pi/2)**2)
 for kind,b1,b2,R in [('counter',b,.5,3),('prepared',2.,1.,8),('eigen',2.,1.,8),('flat',2.,1.,8)]:
  for n,dt,e in [(100,.001,.02),(200,.0005,.02),(200,.0005,.005)]:
   row=run(kind,b1,b2,R,n,dt,e);rows.append(row);print(row,flush=True)
   with open(Path(__file__).with_name('AMO08_margin_results.csv'),'w') as f:
    w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
