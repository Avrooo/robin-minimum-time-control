import numpy as np,pandas as pd,matplotlib.pyplot as plt
from pathlib import Path
p=Path(__file__).resolve().parent;o=p.parent/'figures';o.mkdir(exist_ok=True)
plt.rcParams.update({'font.family':'serif','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'axes.labelsize':10,'legend.fontsize':8,'figure.dpi':180})
mu=np.pi/2;b1=17/(9*mu**2);b2=.5
x=np.linspace(0,1,500); t=np.linspace(0,.35,600);bd=lambda t:(2*np.exp(-mu**2*t)-np.exp(-9*mu**2*t)/9)/mu**2; g=lambda t:2*np.exp(-mu**2*t)-np.exp(-9*mu**2*t)
fig,ax=plt.subplots(1,2,figsize=(7.2,2.6),layout='constrained');ax[0].plot(x,1+2*np.cos(mu*x)/mu**3+np.cos(3*mu*x)/(27*mu**3),label='$u_0$',c='#173d68');ax[0].plot(x,2/mu*np.cos(mu*x)+1/(3*mu)*np.cos(3*mu*x),label='$p_0$',c='#b55a27',ls='--');ax[0].set(xlabel='$x$',ylabel='Initial state / rate',title='(a) Analytical initial data');ax[0].legend(frameon=False);ax[1].plot(t,g(t),c='#173d68',label='$-B_D\'$',lw=1.7);ax[1].axhline(1,c='#b55a27',ls='--',label='$R=1$');ax[1].axvline(.195329,c='.45',ls=':',label='$T^*$');ax[1].set(xlabel='$t$',ylabel='Required coefficient rate',title='(b) Failure of unconstrained hold');ax[1].legend(frameon=False);fig.savefig(o/'counterexample.pdf',bbox_inches='tight');plt.close(fig)
fig,ax=plt.subplots(1,2,figsize=(7.2,2.65),layout='constrained');
for a,R in zip(ax,[1.,3.]):
 d=pd.read_csv(p/f'AMO09_schedule_R{R}_eps0.02.csv'); tt=d.time_numerator/d.time_denominator; bb=b1-(b1-b2)*d.fraction_numerator/d.fraction_denominator; tmax=max(tt)*1.07; t=np.linspace(0,tmax,600);a.plot(t,np.maximum(b2,bd(t)),c='.35',ls='--',label='Unconstrained hold');a.plot(t,np.maximum(b2,b1-R*t),c='#b55a27',ls=':',label='Rate lower envelope');a.plot(tt,bb,c='#173d68',lw=1.8,label='Certified schedule');a.set(xlabel='$t$',ylabel='$B(t)$',title=f'({"a" if R==1 else "b"}) $R={int(R)}$',ylim=(.48,.79));a.legend(frameon=False,loc='upper right');
fig.savefig(o/'certified_schedules.pdf',bbox_inches='tight');plt.close(fig)
d=pd.read_csv(p/'AMO07_grid_results.csv');m=pd.read_csv(p/'AMO08_margin_results.csv');fig,ax=plt.subplots(1,2,figsize=(7.2,2.75),layout='constrained');
for (kind,R),s in d.groupby(['kind','R']):
 if kind=='counter' and R<3: continue
 ax[0].plot(s.n,s['T'],marker='o',ms=3,label=('Two-mode' if kind=='counter' else kind.capitalize()),lw=1.2)
ax[0].set(xlabel='Spatial intervals $N$',ylabel='Discrete completion time',title='(a) Joint refinement');ax[0].legend(frameon=False)
q=m[m.n==200];keys=['counter','prepared','eigen','flat'];X=np.arange(4);w=.32
for i,e in enumerate([.005,.02]):
 y=[q[(q.kind==k)&(q.epsilon==e)].min_q_active.iloc[0] for k in keys];ax[1].bar(X+(i-.5)*w,y,width=w,label=f'$\\epsilon={e}$',color=['#b55a27','#173d68'][i])
ax[1].axhline(0,c='.2',lw=.7);ax[1].set_xticks(X,['Two-mode','Prepared','Eigen','Flat'],rotation=20,ha='right');ax[1].set(ylabel='Minimum sampled relative decay',title='(b) Independent replay');ax[1].legend(frameon=False);fig.savefig(o/'refinement_replay.pdf',bbox_inches='tight');plt.close(fig)
