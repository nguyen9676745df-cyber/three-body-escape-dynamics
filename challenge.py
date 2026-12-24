"""Test the separate prediction G. Relax the far-field constants for hand checking."""
from certify import *
import hashlib
import sys
def need(x):
    if not x:raise ArithmeticError('insufficient bounds')
def challenge():
    prediction=(base/'加试预测.md').read_bytes().replace(b'\r\n',b'\n')
    need(hashlib.sha256(prediction).hexdigest().upper()=='620749F837EAF4B6AA9754FAC2736BC6D9B989C3EFC3C5D47B093A048F5CA874')
    case=dict(m=['1/2']*3,x=['1','0'],w=['0.000000000999',-1],X=[100000000,0],V=['0.50000002949949913003',0])
    z=test(case,'1e-16')
    x,w,X,V=state(case,'1e-16')
    # Check deliberately rounded numbers, independent of near-circle refinement.
    A=Q(99999999)
    upper0=Q(100000001)
    nu,U,L,B,lo,hi,emax=map(Q,['.499','.501','.001','1.03','.99','1.01','1e-7'])
    need(z['status']=='HE' and A<=norm(X).l and norm(X).u<=upper0)
    need(nu<z['nu'].l and U>z['U'].u and L>z['H_bound'].u and B>z['inner_bound'].u)
    need(lo<abs(z['h_inf']).l and hi>abs(z['h_inf']).u and nu<z['v_inf'].l<=z['v_inf'].u<U)
    e0=add(mul(-dot(J(x),w),J(w)),mul(-1/norm(x),x))
    need(norm(e0).u+z['de'].u<emax)
    r=1-B/(2*A)
    C3=3*B**2*U/(nu*r**3)
    bh=B**2/(2*nu*r**2)
    be=(hi+I(2*B).sqrt().u)*B/(2*nu*r**2)
    b1=emax*(L/nu+B)/(2*lo)
    b2=(be/lo+2*bh/lo**2)/2+U*B**2/4+L*B/(2*r)
    # (g-v)R = (g^2-v^2)R/(g+v).
    left=(3-L**2/A-C3/A**2)/(2*U)-b1-b2/A
    right=(3+C3/A**2)/(2*nu)+b1+b2/A
    phase=lo/B**2-(U+1/lo)/(A*r)
    need(left>Q('2.99') and right<Q('3.01') and phase*7>Q(44,7))
    out={'case':case,'radius':'1e-16','constants':[I(t) for t in [left,right,phase]]}
    for k in 'AB':
        gap=z[k]['gap']
        need(gap.u<0)
        start=(Q('2.99')/(-gap.l)-upper0)/U
        stop=(Q('3.01')/(-gap.u)-A)/nu+7
        turns=start*lo/B**2*7/44
        scale=10**(9 if k=='A' else 12)
        need(5*scale<start<stop<7*scale and turns>10**8)
        out[k]=dict(gap=gap,time=I(start,stop),turns_lower=I(turns))
    out['ratio_lower']=I(out['B']['time'].l/out['A']['time'].u)
    need(out['ratio_lower'].l>Q('1022.86') and out['A']['turns_lower'].l>856379005)
    return json.loads(json.dumps(out,default=lambda v:v.pair(10**20)))
if __name__=='__main__':
    data=challenge()
    dst=base/'challenge.json'
    if '--save' in sys.argv:
        with dst.open('x') as f:json.dump(data,f,indent=2)
    elif json.loads(dst.read_text(encoding='utf8'))!=data:raise ValueError('challenge mismatch')
    for name in 'AB':
        print(name, 'time interval', data[name]['time'], 'turns above', data[name]['turns_lower'][0])
    print('PASS: waiting-time ratio above', data['ratio_lower'][0])
