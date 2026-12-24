"""Read-only audit of two finite-state certificates. Python standard library."""
from pathlib import Path
import json
from certify import test, encode, Q

root = Path(__file__).resolve().parent
case = json.loads((root/'cases.json').read_text(encoding='utf8'))['E']
if case != dict(m=['1/2']*3, x=['1','0'], w=['0','-1'], X=['100','0'], V=['0.51','0'], T=135):
    raise ValueError('unexpected E input')
def check():
    output = {}
    for speed in ('0.51', '0.53'):
        initial = dict(case, V=[speed, '0'])
        report = test(initial, '1e-8')
        if report['status'] != 'HE':
            raise ArithmeticError(report)
        for key in ('A', 'B'):
            item = report[key]
            if speed == '0.51':
                passed = (item['classification']=='dip' and item['gap'].u < Q('-0.02012')
                          and item['lower40'].l > Q('0.00449'))
            else:
                passed = (item['classification']=='inc' and item['gap'].l > Q('0.00071')
                          and item['lower_all'].l > Q('0.00056'))
            if not passed:
                raise ArithmeticError((speed, key, item))
        output[speed] = dict(initial=initial, radius='1e-8', result=report)
    return json.loads(json.dumps(output,default=encode))

if __name__=='__main__':
    results=check()
    expected=json.loads((root/'bounds.json').read_text(encoding='utf8'))
    if results!=expected:
        raise ValueError('stored table changed')
    for v, block in results.items():
        for key in 'AB':
            r=block['result'][key]
            print(v,key,r['classification'],'gap',r['gap'],'lower40',r['lower40'][0],'lower_all',r['lower_all'][0])
    print('PASS: two input boxes, four member checks. Mathematical estimates require separate review.')
