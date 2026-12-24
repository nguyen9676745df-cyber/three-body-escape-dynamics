"""Independent rational inequalities for example G only. No trajectory samples.
Uses only the input fields of challenge.json. Shares the analytical estimates
in delay-en.md, but does not import the original interval software.
Run with python -B -S audit_delay.py. Printed decimals are for display only.
"""
from fractions import Fraction as Q
from pathlib import Path
import json


def check(condition, label):
    if not condition:
        raise ArithmeticError(label)


def main():
    data = json.loads(Path(__file__).with_name('challenge.json').read_text(encoding='utf8'))
    a, z, r, eps = map(Q, ('9.99e-10', '0.50000002949949913003', '1e8', '1e-16'))
    c = data['case']
    check(Q(data['radius']) == eps and list(map(Q, c['m'])) == [Q(1, 2)]*3, 'box')
    for key, value in [('x', [1, 0]), ('w', [a, -1]), ('X', [r, 0]), ('V', [z, 0])]:
        check(list(map(Q, c[key])) == value, key)
    # All input components vary by eps. Use L1 bounds on norm changes.
    A, B, nu, U, L = map(Q, ('99999999', '1.03', '.499', '.501', '.001'))
    lo, hi, W = map(Q, ('.99', '1.01', '1.44'))
    d = A - B/2
    g0 = ((r-eps)*(z-eps)-eps**2)/(r+2*eps)
    check(r-2*eps>A and 1+2*eps<B and d>0 and g0>0 and g0**2-3/d>nu**2, 'radial')
    check(z+2*eps+3/(2*nu*d)<U and W**2>2*B, 'speeds')
    # h0 = x cross w, e0 = -h0 Jw - x/|x|. The unit-vector
    # displacement satisfies |x/|x| - (1,0)| <= 2 |x-(1,0)|.
    h0err = 2*eps+eps**2+eps*(a+eps)
    hx = h0err+B**2/(2*nu*d**2)
    check(1-hx>lo and 1+hx<hi, 'angular momentum')
    check((r+eps)*eps+eps*(z+eps)+3*B**2/(8*nu*d**2)<L, 'outer angular momentum')
    ex = h0err*(1+eps)+eps+4*eps
    ey = h0err*(a+eps)+eps+eps/(1-2*eps)
    de = (hi+W)*B/(2*nu*d**2)
    emax = ex+a+ey+de
    check(emax<Q('1e-7') and (1+hx)**2<B*(1-emax), 'binary confinement')
    # n is within |N0-(1,0)| + integral of L/R^2 of (1,0).
    ferr = ey+de+emax*(4*eps/r+L/(nu*A))
    # v^2 from the outer energy, using the tighter R0 bounds here.
    err = 3*B**2*U/(nu*d**3)
    v0, ve = Q('.4999999994995'), Q('1.1e-16')
    check((v0-ve)**2<(z-eps)**2-3/(r-2*eps)-err, 'limiting speed lower')
    check((v0+ve)**2>(z+eps)**2+eps**2-3/(r+2*eps)+err, 'limiting speed upper')
    gap_error = ve+(ferr+(1+a)*hx)/(2*(1-hx))
    check(gap_error<Q('5.2e-16'), 'gap width')
    # Bound R(g-v), then the moving line of sight. Use rational 1.44 > sqrt(2B).
    rho = 1-B/(2*A)
    C = 3*B**2*U/(nu*rho**3)
    bh, be = B**2/(2*nu*rho**2), (hi+W)*B/(2*nu*rho**2)
    b1 = emax*(L/nu+B)/(2*lo)
    b2 = (be/lo+2*bh/lo**2)/2+U*B**2/4+L*B/(2*rho)
    low, high = Q('2.993'), Q('3.007')
    check((3-L**2/A-C/A**2)/(2*U)-b1-b2/A>low, 'all phases')
    check((3+C/A**2)/(2*nu)+b1+b2/A<high, 'alignment')
    check(7*(lo/B**2-(U+1/lo)/(A*rho))>Q(44,7), 'phase recurrence')
    times = {}
    for name, sign in [('A', 1), ('B', -1)]:
        advantage = (1+sign*a)/2-v0
        delta = Q('5.2e-16')
        check(advantage>delta, name)
        start = (low/(advantage+delta)-(r+1))/U
        end = (high/(advantage-delta)-(r-1))/nu+7
        turns = start*lo/B**2*7/44
        times[name] = (start,end)
        check(turns>856379005 and end>start, 'turns')
        print(name, 'time bounds (approx)',float(start),float(end),'complete turns at least',int(turns))
    ratio = times['B'][0]/times['A'][1]
    check(ratio>Q('1022.86'), 'ratio')
    print('PASS: lower bound on waiting-time ratio (approx)',float(ratio))


if __name__ == '__main__':
    main()
