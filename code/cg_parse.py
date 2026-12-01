import re, glob, sys, os
R = sys.argv[1]
def parse(p):
    t = open(p).read()
    g = lambda k: int(re.search(k + r':\s+([\d,]+)', t).group(1).replace(',', ''))
    return g('I\s+refs'), g('D\s+refs'), g('D1\s+misses'), g('LLd\s+misses')
rows = []
for n in (100000, 1000000):
    base = parse(f'{R}/cg_NONE_{n}.txt')
    for a in ['BHS-M', 'BHS-P', 'BHS-F', 'HS-C', 'HS-BU', 'STD']:
        v = parse(f'{R}/cg_{a}_{n}.txt')
        d = [x - b for x, b in zip(v, base)]
        rows.append(f'{a},{n},{d[0]/n:.2f},{d[1]/n:.2f},{d[2]/n:.3f},{d[3]/n:.3f}')
open(f'{R}/cg_summary.csv', 'w').write('algo,n,ir_per_elem,dref_per_elem,d1_per_elem,ll_per_elem\n' + '\n'.join(rows) + '\n')
print(open(f'{R}/cg_summary.csv').read())
