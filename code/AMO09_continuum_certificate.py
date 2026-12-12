"""All-time continuum certificate for normalized two-mode counterexample.
Exact rational time and normalized coefficient knots; interval transcendental
constants, outward IEEE-754 interval modal evolution; no FD replay in proof.
"""
import numpy as np, csv, argparse
from pathlib import Path
from mpmath import iv
from AMO07_discrete_global import setup
from AMO08_margin_test import step
iv.dps=35
OUT=Path(__file__).parent; S=10**12

def bounds(x):return np.nextafter(float(x.a),-np.inf),np.nextafter(float(x.b),np.inf)
def down(x):return np.nextafter(x,-np.inf)
def up(x):return np.nextafter(x,np.inf)
def mul_pos(al,ah,xl,xh):return down(np.where(xl>=0,al,ah)*xl),up(np.where(xh>=0,ah,al)*xh)
def mul_scalar(al,ah,f):return (down(al*f),up(ah*f)) if f>=0 else (down(ah*f),up(al*f))
def isum(a,upper):
 n=len(a); s=float(np.sum(a)); m=float(np.max(np.abs(a))); err=up((2*n*n*2**-52)*m+1e-290)
 return float(up(s+err) if upper else down(s-err))
def prod(a,b,c,d):
 v=[a*c,a*d,b*c,b*d];return down(min(v)),up(max(v))
def schedule(eps,n=200,R=3.):
 dt=.0005;mu=np.pi/2;b1=17/(9*mu**2);b2=.5;R=R-1e-7
 u,A,D=setup(n,b1,'counter');L=A+b1*D;base0,at0,_=step(n,dt,0);base,at,hold=step(n,dt,eps);bs=[b1];wait=0
 while np.min(-(L@u)/u)<2*eps-1e-10:
  u=at0(base0(u),b1);bs.append(b1);wait+=1
 while bs[-1]>b2+1e-11:
  b=bs[-1];y=base(u);bn=min(b,max(b2,b-R*dt,hold(y,u[-1])));u=at(y,bn);bs.append(bn)
 d=np.rint((b1-np.array(bs))/(b1-b2)*S).astype(np.int64);d[0]=0;d[-1]=S;assert np.all(np.diff(d)>=0)
 return d,wait

def coefficients(N,sub):
 pi=iv.pi;mu=pi/2;h=iv.mpf(1)/(2000*sub);b1=17/(9*mu**2);arr=[[] for _ in range(12)]
 for j in range(N+1):
  lam=(j*pi)**2
  if j==0:
   a=iv.mpf(1);b=h;aa=a;bb=h/2;u=1+2/mu**4-1/(81*mu**4);p=2/mu**2-1/(9*mu**2)
  else:
   a=iv.exp(-lam*h);aa=iv.exp(-lam*h/2);b=2*(1-a)/lam;bb=2*(1-aa)/lam
   c1=2*mu/(mu**2-lam);c3=-6*mu/(9*mu**2-lam);u=2/mu**3*c1+1/(27*mu**3)*c3;p=2/mu*c1+1/(3*mu)*c3
  for idx,z in enumerate((a,b,aa,bb,u,p)):
   lo,hi=bounds(z);arr[2*idx].append(lo);arr[2*idx+1].append(hi)
 return [np.array(x) for x in arr],b1

def certify(eps,N,sub,R=3.):
 d,wait=schedule(eps,R=R);vals,b1=coefficients(N,sub);al,ah,bl,bh,aal,aah,bbl,bbh,ul,uh,pl,ph=vals
 am=(aal+aah)/2;bm=(bbl+bbh)/2;bm_sum=np.sum(bm);uc=(ul+uh)/2;pc=(pl+ph)/2
 # For j>N>=16, exact initial trace tails <= .2/N (u), .7/N (p);
 # kernel forcing tail <= .203/N times maximum flux magnitude.
 assert N>=16
 tailu0=up(.2/N);tailp0=up(.7/N);maxfu=maxfp=gu=gp=0.;minp=float('inf');maxrate=0.
 dif=b1-iv.mpf('.5');b1c=float(b1.mid)
 for j in range(len(d)-1):
  l=int(d[j]);r=int(d[j+1]);sl,sh=bounds(-dif*iv.mpf(r-l)*2000/S);maxrate=max(maxrate,-sl)
  for i in range(sub):
   # exact rational interpolation; use interval arithmetic for endpoint bounds
   flo=iv.mpf(l*sub+(r-l)*i)/(S*sub);fhi=iv.mpf(l*sub+(r-l)*(i+1))/(S*sub)
   blo,_=bounds(b1-dif*fhi);_,bhi=bounds(b1-dif*flo);bm0=(blo+bhi)/2;sm=(sl+sh)/2
   # These fluxes are arbitrary exact dyadic constants; collocation only chooses them.
   um=np.sum(am*uc)/(1+bm0*bm_sum);fu=-bm0*um
   pm=(np.sum(am*pc)+bm_sum*sm*um)/(1+bm0*bm_sum);fp=sm*um-bm0*pm
   maxfu=max(maxfu,abs(fu));maxfp=max(maxfp,abs(fp))
   ful,fuh=mul_scalar(bl,bh,fu);fpl,fph=mul_scalar(bl,bh,fp)
   uln,uhn=mul_pos(al,ah,ul,uh);pln,phn=mul_pos(al,ah,pl,ph)
   uln=down(uln+ful);uhn=up(uhn+fuh);pln=down(pln+fpl);phn=up(phn+fph)
   # Every exact exponential mode is monotone on each constant-flux cell.
   tu=up(tailu0+up(up(.203/N)*maxfu));tp=up(tailp0+up(up(.203/N)*maxfp))
   lo_u=down(isum(np.minimum(ul,uln),False)-tu);hi_u=up(isum(np.maximum(uh,uhn),True)+tu)
   lo_p=down(isum(np.minimum(pl,pln),False)-tp);hi_p=up(isum(np.maximum(ph,phn),True)+tp)
   a,b=prod(blo,bhi,lo_u,hi_u);gu=max(gu,abs(down(fu+a)),abs(up(fu+b)))
   a,b=prod(blo,bhi,lo_p,hi_p);c,e=prod(sl,sh,lo_u,hi_u)
   gp=max(gp,abs(down(down(fp+a)-e)),abs(up(up(fp+b)-c)))
   if j>=wait:minp=min(minp,lo_p)
   ul,uh,pl,ph=uln,uhn,pln,phn;uc=(ul+uh)/2;pc=(pl+ph)/2
  if j%100==0:print('step',j,'of',len(d)-1,'residuals',gu,gp,'min',minp,flush=True)
 Eu=up(gu/.5);Ep=up(up(gp+up(maxrate*Eu))/.5);cert=down(minp-Ep)
 result=dict(R=R,epsilon=eps,modes=N,substeps=sub,wait=wait/2000,T=(len(d)-1)/2000,max_rate=maxrate,flux_residual_u=gu,flux_residual_p=gp,error_u=Eu,error_p=Ep,min_approx_p=minp,certified_lower_p=cert,certified=bool(cert>0 and maxrate<=R))
 with open(OUT/f'AMO09_schedule_R{R}_eps{eps}.csv','w') as f:
  w=csv.writer(f);w.writerow(['time_numerator','time_denominator','fraction_numerator','fraction_denominator']);w.writerows((j,2000,int(x),S) for j,x in enumerate(d))
 print('RESULT',result,flush=True);return result
if __name__=='__main__':
 a=argparse.ArgumentParser();a.add_argument('--R',type=float,default=3.);a.add_argument('--eps',type=float,default=.02);a.add_argument('--modes',type=int,default=2048);a.add_argument('--sub',type=int,default=32);o=a.parse_args();r=certify(o.eps,o.modes,o.sub,o.R)
 with open(OUT/f'AMO09_certificate_R{o.R}_eps{o.eps}.csv','w') as f:w=csv.DictWriter(f,fieldnames=r);w.writeheader();w.writerow(r)
