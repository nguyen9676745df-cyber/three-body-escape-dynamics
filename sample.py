"""Optional numerical illustration. Only the central initial states are integrated."""
import csv
import sys
from experiment import cases, integrate

def samples():
    for v in ('0.51','0.53'):
        c=dict(cases['E'], V=[v,'0'])
        report,_=integrate(c)
        for e in report['events']:
            if e['kind'] in ('rate_min','D_max','D_min'):
                yield (v,e['member'],e['kind'],format(e['t'],'.12f'),format(e['rate'],'.12f'))

if __name__=='__main__':
    writer=csv.writer(sys.stdout,lineterminator='\n')
    writer.writerow(['initial_speed','member','kind','time','distance_rate'])
    writer.writerows(samples())
