"""Exact rational enclosures, with outward integer square roots. G = 1.
Input: positive exact masses, axis-aligned Jacobi boxes. No numerical integration.
"""
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
import json
base=Path(__file__).resolve().parent
DEN=10**32

def rat(x):
    if isinstance(x,float): raise TypeError("use fractions or decimal strings")
    return Q(x)
def down(a,d=DEN): return Q((a*d)//1,d)
def up(a,d=DEN): return -down(-a,d)
class I:
    def __init__(self,x,r=None):
        if isinstance(x,I):
            self.l,self.u=x.l,x.u
            return
        self.l=down(rat(x))
        self.u=up(rat(x if r is None else r))
        if self.l>self.u: raise ValueError("empty box")
    def __add__(self,b):
        b=I(b)
        return I(self.l+b.l,self.u+b.u)
    __radd__=__add__
    def __neg__(self): return I(-self.u,-self.l)
    def __sub__(self,b): return self+-I(b)
    def __rsub__(self,b): return I(b)+-self
    def __mul__(self,b):
        b=I(b)
        p=[i*j for i in (self.l,self.u) for j in (b.l,b.u)]
        return I(min(p),max(p))
    __rmul__=__mul__
    def __truediv__(self,b):
        if not isinstance(b,I): return self*(1/rat(b))
        b=I(b)
        if b.l<=0<=b.u: raise ZeroDivisionError()
        return self*I(1/b.u,1/b.l)
    def __rtruediv__(self,b): return I(b)/self
    def __abs__(self):
        if self.u<=0: return -self
        return I(max(0,self.l),max(-self.l,self.u))
    def sq(self):
        a=abs(self)
        return I(a.l*a.l,a.u*a.u)
    def sqrt(self):
        if self.l<0: raise ValueError('negative sqrt')
        return I(Q(isqrt((self.l*DEN**2)//1),DEN),Q(1+isqrt((self.u*DEN**2)//1),DEN))
    def expand(self,r):
        if r<0: raise ValueError('negative error')
        return self+I(-r,r)
    def pair(self,d=10**12):
        def fmt(x):
            y=abs(int(x*d))
            return ('-' if x<0 else '')+str(y//d)+'.'+str(y%d).zfill(len(str(d))-1)
        return [fmt(down(self.l,d)),fmt(up(self.u,d))]
def mul(a,x): return [a*z for z in x]
def add(x,y): return [a+b for a,b in zip(x,y)]
def dot(x,y): return sum(a*b for a,b in zip(x,y))
def J(x): return [-x[1],x[0]]
def norm2(x): return sum(z.sq() for z in x)
def norm(x): return norm2(x).sqrt()
def state(case,radius):
    r=rat(radius)
    if r<0: raise ValueError("negative radius")
    def unpack(k):
        if len(case[k])!=2: raise ValueError('need planar data')
        return [I(z).expand(r) if not isinstance(z,list) else I(*z).expand(r) for z in case[k]]
    return tuple(unpack(k) for k in ['x','w','X','V'])

def test(case,radius="1e-8"):
    a,b,beta=map(rat,case['m'])
    if min(a,b,beta)<=0: raise ValueError("positive masses required")
    x,w,X,V=state(case,radius)
    mu=a+b
    K=mu+beta
    p,q=a/mu,b/mu
    rho=max(p,q)
    kappa=a*b*K/(mu*mu*beta)
    h=dot(J(x),w)
    H=dot(J(X),V)
    s,R=norm(x),norm(X)
    A=R.l
    def unknown(reason): return dict(status="?",reason=reason)
    if min(s.l,A,abs(h).l,I(mu).l)<=0: return unknown('initial separation, mass precision or angular momentum')
    N=mul(1/R,X)
    g=dot(N,V)
    e=add(mul(-h/mu,J(w)),mul(-1/s,x))
    e0=norm(e).u
    if g.l<=0 or norm(V).l<=0 or e0>=1: return unknown('not uniformly outgoing or elliptic')
    apo=abs(h).u**2/(mu*(1-e0))
    for fac in ('1.02','1.05','1.1','1.2','1.3','1.5','2','3','5','10'):
        B=up(apo*Q(fac),10**12)
        d=A-rho*B
        if d<=0 or B<=s.u: continue
        v2=g.l**2-2*K/d
        if v2<=0: continue
        nu=I(v2).sqrt().l
        if nu<=0: continue
        dh=beta*B**2/(nu*d**2)
        hstar=abs(h).l-dh
        hu=abs(h).u+dh
        if hstar<=0: continue
        W=I(2*mu*B).sqrt().u
        de=(hu+W)*beta*B/(mu*nu*d**2)
        if e0+de<1 and hu**2<mu*B*(1-e0-de): break
    else: return unknown('no bootstrap radius in search list')
    Hstar=abs(H).u+kappa*dh
    U=norm(V).u+K/(nu*d)
    v2inf=(norm2(V)-2*K/R).expand(8*K*p*q*B**2*U/(nu*d**3))
    vi=I(max(nu**2,v2inf.l),v2inf.u).sqrt()
    ang=K*Hstar/(2*nu**3*A**2)+4*K*p*q*B**2/(nu**2*d**3)
    k=dot(e,J(mul(1/norm(V),V))).expand(de+e0*ang)
    k=I(max(k.l,-e0-de),min(k.u,e0+de))
    hi=h.expand(dh)
    if abs(hi).l<=0: return unknown('angular momentum below working precision')
    out=dict(status='HE',inner_bound=I(B),nu=I(nu),d=I(d),U=I(U),H_bound=I(Hstar),
             dh=I(dh),de=I(de),h_inf=hi,v_inf=vi,angular=I(ang),F_inf=k)
    for member,c in [('A',-q),('B',p)]:
        C=abs(c)
        z=c*mu/hi
        sig=1 if (c>0)==(h.l>0) else -1
        threshold=abs(z)*(1+sig*k)
        gap=vi-threshold
        label='inc' if gap.l>0 else ('dip' if gap.u<0 else '?')
        r=None
        if label!='?':
            r=A
            while True:
                delta=r-rho*B
                eh=beta*B**2/(nu*delta**2)
                ee=(hu+W)*beta*B/(mu*nu*delta**2)
                err=(K/(nu*delta)+(Hstar/nu+2*C*B)/r*(U+2*C*mu/hstar)
                    +C*mu*(ee/hstar+2*eh/hstar**2))
                if err<abs(gap).l: break
                r=2*r
        # Direct lower bounds on the actual derivative at all times or up to t=40.
        factor=I(1-(C*B/A)**2).sqrt().l
        align=dot(e,J(N)).expand(de+e0*(Hstar/(nu*A)+2*C*B/A))
        top=abs(z).u*(1+sig*align).u
        def lower(v):
            return I(v*factor-Hstar*C*B/(A*(A-C*B))-top)
        upto40=I(v2+2*K/(R.u+40*U-rho*B)).sqrt().l
        out[member]=dict(classification=label,threshold=threshold,gap=gap,
                         phase_radius=None if r is None else I(r),lower_all=lower(nu),lower40=lower(upto40))
    return out
def encode(v):
    if isinstance(v,I): return v.pair()
    raise TypeError(type(v))
def results():
    cases=json.loads((base/'cases.json').read_text())
    out={k:test(c) for k,c in cases.items()}
    extra=base/'oldbox.json'
    if extra.is_file(): out['Burrau70']=test(json.loads(extra.read_text()),'0')
    return out
if __name__=='__main__':
    import sys
    out=results()
    for name,d in out.items():
        if d['status']!='HE': print(name,d);continue
        print(name,'B',d['inner_bound'].pair()[1],d['v_inf'].pair())
        for k in 'AB':
            s=d[k]
            print(k,s['classification'],s['gap'].pair(),s['lower_all'].pair()[0],s['lower40'].pair()[0],s['phase_radius'] and s['phase_radius'].pair()[1])
    data=json.loads(json.dumps(out,default=encode))
    if '--save' in sys.argv:
        with (base/'certificates.json').open('x') as f: json.dump(data,f,indent=2)
    elif (base/'certificates.json').exists():
        if data!=json.loads((base/'certificates.json').read_text()): raise ValueError('certificate data differ')
        print('certificates match')
