# Compares two values.json files of fuzz_run.mjs: python3 tools/regress.py new.json baseline.json
import json,sys
n=json.load(open(sys.argv[1])); b=json.load(open(sys.argv[2]))
same=0
for k in n:
    if k not in b: continue
    a,c=n[k],b[k]
    def f(x): return x.get('error') or f"v{x.get('volume',0):.10g} a{x.get('area',0):.10g} F{x.get('faces')} valid{x.get('valid')}"
    if ('error' in a)!=('error' in c) or a.get('valid')!=c.get('valid') or a.get('faces')!=c.get('faces') or \
       ('volume' in a and abs(a['volume']-c['volume'])>1e-9*abs(c['volume'])+1e-9) or ('area' in a and abs(a['area']-c['area'])>1e-8*abs(c['area'])):
        print(k,'NEW',f(a),'| OLD',f(c))
    else: same+=1
print('same',same)
