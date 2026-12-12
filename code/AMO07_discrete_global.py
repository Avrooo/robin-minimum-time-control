"""AMO07 pilot: exact discrete greedy (up to floating point), enumeration, SQP and independent replay.
Node-centered backward Euler with Robin ghost-point closure; no continuum error certification.
Run: python AMO07_discrete_global.py
"""
import numpy as np
from scipy.linalg import solve_banded
from scipy.optimize import minimize, brentq
from scipy.integrate import solve_ivp
from scipy.sparse import diags
from itertools import product
import csv, time
from pathlib import Path
OUT=Path(__file__).resolve().parent

def setup(n,b1,kind):
    x=np.linspace(0,1,n+1); dx=1/n; mu=np.pi/2
    A=diags([np.ones(n),-2*np.ones(n+1),np.ones(n)],[-1,0,1],format='lil')/dx**2
    A[0,1]=A[-1,-2]=2/dx**2; A=A.tocsr()
    D=diags([np.r_[np.zeros(n),-2/dx]],[0],format='csr')
    if kind=='counter': p=2/mu*np.cos(mu*x)+1/(3*mu)*np.cos(3*mu*x)
    elif kind=='eigen':
        k=brentq(lambda k:k*np.tan(k)-b1,1e-9,mu-1e-9); p=k*k*np.cos(k*x)
    elif kind=='prepared':
        y=solve_ivp(lambda t,y:(A+b1*D)@y,[0,.1],np.ones(n+1),method='BDF',jac=A+b1*D,rtol=1e-10,atol=1e-12).y[:,-1]
        p=-(A+b1*D)@y
    elif kind=='flat': p=(1-x*x)**3
    else: raise ValueError(kind)
    from scipy.sparse.linalg import spsolve
    u=spsolve(-(A+b1*D),p); u/=u[-1]
    return u,A,D

def stepper(n,dt):
    d=dt*n*n
    ab=np.zeros((3,n+1)); ab[1]=1+2*d; ab[0,1:]=-d; ab[2,:-1]=-d; ab[0,1]=-2*d; ab[2,-2]=-2*d
    z=solve_banded((1,1),ab,np.eye(n+1)[:,-1]); k=2*dt*n
    def base(u): return solve_banded((1,1),ab,u)
    def at(y,b): return y-z*(k*b*y[-1]/(1+k*b*z[-1]))
    def hold(y,s): return (y[-1]/s-1)/(k*z[-1])
    return base,at,hold

def greedy(n,dt,b1,b2,R,kind):
    u,A,D=setup(n,b1,kind); base,at,hold=stepper(n,dt)
    us=[u.copy()]; bs=[b1]; max_inc=0.; max_state=0.; min_flux=1.; start=time.perf_counter()
    while bs[-1]>b2+1e-12:
        b=bs[-1]; y=base(u); req=hold(y,u[-1]); bn=max(b2,b-R*dt,req)
        if bn>b+1e-8: raise RuntimeError((kind,n,dt,b,req))
        bn=min(b,bn); un=at(y,bn); max_inc=max(max_inc,un[-1]-u[-1]);max_state=max(max_state,np.max(un-u)); u=un;bs.append(bn);us.append(u.copy())
        if len(bs)>100000: raise RuntimeError('too many steps')
    elapsed=time.perf_counter()-start
    bs=np.array(bs); us=np.array(us); t=np.arange(len(bs))*dt
    # report first grid completion, not interpolated endpoint
    last=(A+b2*D)@us[-1]
    return t,bs,us,dict(kind=kind,n=n,dt=dt,R=R,B1=b1,B2=b2,T=t[-1],area=np.trapezoid(bs-b2,t),max_surface_inc=max_inc,max_state_inc=max_state,max_final_rate=np.max(last),sec=elapsed)

def enumerate_small():
    n=12;dt=.04;b1=.8;b2=.5;R=1.25;H=10;delta=.05
    u,A,D=setup(n,b1,'flat');base,at,hold=stepper(n,dt)
    feasible=[]; tested=0
    # all 2^10 schedules of either no reduction or .05, ending at target
    for steps in product((0,1),repeat=H):
        if sum(steps)!=6:continue
        tested+=1; b=b1; state=u.copy(); path=[b]; ok=True
        for s in steps:
            b=max(b2,b-s*delta); new=at(base(state),b)
            if new[-1]>state[-1]+1e-12:ok=False;break
            state=new;path.append(b)
        if ok:feasible.append(path)
    # same greedy with quantization and same allowed reduction .05
    state=u.copy(); path=[b1]
    for j in range(H):
        b=path[-1]; y=base(state); lower=max(b2,b-delta)
        bn=lower if at(y,lower)[-1]<=state[-1]+1e-12 else b
        state=at(y,bn);path.append(bn)
    F=np.array(feasible); least=F.min(axis=0) if len(F) else None
    assert least is not None and np.allclose(path,least) and any(np.allclose(path,f) for f in F)
    return tested,len(F),path

def sqp_test(kind='counter', R=1.):
    n=30;dt=.02;mu=np.pi/2;b1,b2=(17/(9*mu**2),.5) if kind=='counter' else (2.,1.)
    t,bs,us,g=greedy(n,dt,b1,b2,R,kind); H=len(bs)-1+4; gpath=np.r_[bs,np.full(4,b2)]
    u,A,D=setup(n,b1,kind);base,at,hold=stepper(n,dt)
    def path(z):return np.r_[b1,z,b2]
    def con(z):
        b=path(z);state=u.copy(); monot=[]
        for bn in b[1:]:
            new=at(base(state),bn);monot.append(state[-1]-new[-1]);state=new
        return np.r_[-np.diff(b),R*dt+np.diff(b),monot]
    def obj(z):return dt*np.sum(z-b2)
    rng=np.random.default_rng(15);results=[]
    for j in range(6):
        if j==0:z=np.linspace(b1,b2,H+1)[1:-1]
        elif j==1:z=gpath[1:-1]
        else:
            weights=rng.uniform(.5,1.5,H);z=(b1-(b1-b2)*np.cumsum(weights)/sum(weights))[:-1]
        res=minimize(obj,z,method='SLSQP',bounds=[(b2,b1)]*(H-1),constraints=[{'type':'ineq','fun':con}],options={'ftol':1e-12,'maxiter':400})
        results.append((j,res.success,res.fun,float(np.min(con(res.x))),float(np.max(np.abs(path(res.x)-gpath))),res.nit))
    return obj(gpath[1:-1]),results

def replay(t,bs,kind,b1,b2,n=300):
    u,A,D=setup(n,b1,kind);dt=t[1]; end=t[-1]+.2
    def b(s):return np.interp(s,t,bs)
    sol=solve_ivp(lambda s,y:(A+b(s)*D)@y,[0,end],u,method='BDF',jac=lambda s,y:A+b(s)*D,rtol=2e-9,atol=2e-11,max_step=dt/4,dense_output=True)
    tt=np.linspace(0,end,int(end/dt*10)+1); v=sol.sol(tt)[-1];rise=np.max(v-np.minimum.accumulate(v));
    return rise, np.max(np.diff(v)), sol.success

def main():
    mu=np.pi/2; b=17/(9*mu**2); rows=[]; traces={}
    for kind,b1,b2,R in [('counter',b,.5,1.),('counter',b,.5,.2),('counter',b,.5,3.),('prepared',2.,1.,8.),('eigen',2.,1.,8.),('flat',2.,1.,8.)]:
        for n,dt in [(50,.004),(100,.002),(200,.001),(400,.0005)]:
            t,bs,us,res=greedy(n,dt,b1,b2,R,kind); rows.append(res); print(res,flush=True)
        rise,inc,ok=replay(t,bs,kind,b1,b2,n=600);print('REPLAY',kind,R,rise,inc,ok,flush=True)
        res.update(replay_rise=rise,replay_max_inc=inc,replay_success=ok)
        traces[(kind,R)]=(t,bs,us[:,-1])
    with open(OUT/'AMO07_grid_results.csv','w') as f:
        w=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for r in rows for k in r)));w.writeheader();w.writerows(rows)
    tested,feasible,path=enumerate_small();print('ENUM',tested,feasible,path,flush=True)
    res=[]
    for kind,R in [('counter',1.),('counter',3.),('flat',8.)]:
        a,rr=sqp_test(kind,R); print('SQP',kind,R,'objective greedy',a,'results',rr,flush=True);res.extend((kind,R,a,*r) for r in rr)
    with open(OUT/'AMO07_sqp_results.csv','w') as f:
        w=csv.writer(f);w.writerow(['kind','R','greedy_objective','start','success','objective','min_constraint','max_path_diff','iterations']);w.writerows(res)
    with open(OUT/'AMO07_counter_trace.csv','w') as f:
        w=csv.writer(f);w.writerow(['time','B','surface']);w.writerows(zip(*traces[('counter',1.)]))
if __name__=='__main__':main()
