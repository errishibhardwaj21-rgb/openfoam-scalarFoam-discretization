import re,sys,numpy as np
def read(f):
    s=open(f).read()
    m=re.search(r'internalField\s+nonuniform\s+List<(\w+)>\s*(\d+)\s*\((.*?)\n\)\s*;',s,re.S)
    if not m:
        m2=re.search(r'internalField\s+uniform\s+([^;]+);',s); return ('uniform',m2.group(1))
    body=m.group(3)
    if m.group(1)=='scalar': return np.array(body.split(),float)
    return np.array([[float(v) for v in t.split()] for t in re.findall(r'\(([^()]*)\)',body)])
