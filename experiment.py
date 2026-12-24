"""Floating point cross-check only. Run with the cases in this directory."""
from pathlib import Path
from fractions import Fraction
import json
import numpy as np
import scipy
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

base = Path(__file__).resolve().parent
cases=json.loads((base/'cases.json').read_text())
def vec(a):
    return np.array([float(Fraction(v)) for v in a])
def f(x):
    return x/(x@x)**1.5
def integrate(case,rtol=6e-14,step=.05):
    a,b,m=vec(case['m'])
    M=a+b
    cA,cB=-b/M,a/M
    end=case['T']
    def rhs(t,z):
        x,w,X,V=z.reshape(4,2)
        fA,fB=f(X+cA*x),f(X+cB*x)
        return np.concatenate((w,-M*f(x)+m*(fA-fB), V,-(M+m)/M*(a*fA+b*fB)))
    z0=np.concatenate([vec(case[k]) for k in ['x','w','X','V']])
    s=solve_ivp(rhs,(0,end),z0,rtol=rtol,atol=rtol/10,max_step=step,method="DOP853",dense_output=True)
    if not s.success: raise RuntimeError(s.message)
    def vals(t,c):
        z=s.sol(t)
        x,w,X,V=z.reshape(4,2)
        _,u,_,U=rhs(t,z).reshape(4,2)
        y,dy,ddy=X+c*x,V+c*w,U+c*u
        D=np.linalg.norm(y)
        rate=(y@dy)/D
        return D,rate,(dy@dy+y@ddy-rate**2)/D
    report={'steps':len(s.t)-1,'events':[]}
    for member,c in [('A',cA),('B',cB)]:
        def roots(which,grid):
            fn=lambda t:vals(t,c)[which]
            v=[fn(t) for t in grid]
            result=[brentq(fn,t,u,xtol=5e-14) for t,u,l,r in zip(grid,grid[1:],v,v[1:]) if l*r<0]
            return sorted(result+[t for t,z in zip(grid,v) if z==0 and 0<t<end])
        stationary=roots(2,s.t)
        grid=[0.]+stationary+[float(end)]
        turns=roots(1,grid)
        for t in stationary+turns:
            D,rate,slope=vals(t,c)
            if t in stationary:
                kind='rate_min' if vals(t-1e-5,c)[2]<0 else 'rate_max'
            else: kind='D_min' if slope>0 else 'D_max'
            report['events'].append(dict(t=t,member=member,kind=kind,D=D,rate=rate,slope=slope))
        signed=[(vals(t,c)[1],t) for t in grid]
        report[member]=dict(n=len(turns),first=turns[0] if turns else None,
            minimum=min(signed),maximum=max(signed),minimum40=min([(vals(40,c)[1],40)]+[x for x in signed if x[1]<=40]))
    report['events'].sort(key=lambda e:e['t'])
    return report,s.sol
def check(ref,alt):
    keys=lambda row:[(e['member'],e['kind']) for e in row['events']]
    if keys(ref)!=keys(alt): raise ValueError('inconsistent event sequences')
    return {k:max(abs(float(r[k])-float(s[k])) for r,s in zip(ref['events'],alt['events'])) for k in ['t','D','rate']}
if __name__=='__main__':
    data={'scipy':scipy.__version__,'numpy':np.__version__,'cases':{}}
    for name,case in cases.items():
        result,_=integrate(case)
        coarse,_=integrate(case,2e-11,.1)
        result['vs_coarse']=check(result,coarse)
        independent=json.loads((base/'replay'/f'{name}.json').read_text(encoding='utf-8-sig'))
        result['vs_replay']=check(result,independent['fine'])
        data['cases'][name]=result
        print(name,[(result[k]['n'],round(result[k]['minimum'][0],9),result[k]['first']) for k in 'AB'],result['vs_replay'])
    print('events',sum(len(v['events']) for v in data['cases'].values()))
    with (base/'experiment.json').open('x') as out: json.dump(data,out,indent=2)
