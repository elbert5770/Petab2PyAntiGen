import pandas as pd, os, sys, re, json, math
from collections import Counter
root = sys.argv[1]
MATH={'sqrt','exp','log','ln','log10','abs','sin','cos','pi','pow','max','min','piecewise','time'}
for name in sorted(os.listdir(root)):
    d=os.path.join(root,name,'v1')
    if not os.path.isdir(d): continue
    par=pd.read_csv(d+'/parameters.tsv',sep='\t'); obs=pd.read_csv(d+'/observables.tsv',sep='\t'); meas=pd.read_csv(d+'/measurements.tsv',sep='\t')
    if 'noiseParameters' not in meas: meas['noiseParameters']=float('nan')
    est=set(par[par.estimate==1].parameterId); allp=set(par.parameterId)
    ob=obs.set_index('observableId')
    cats=Counter(); examples={}
    for oid,g in meas.groupby('observableId'):
        f=str(ob.loc[oid,'noiseFormula']).strip()
        nps = g['noiseParameters'].astype(object).where(g['noiseParameters'].notna(),'').astype(str).unique()
        for npstr in nps:
            toks=[t.strip() for t in npstr.split(';')] if npstr!='' else []
            expr=f
            for i,t in enumerate(toks,1):
                expr=re.sub(rf'noiseParameter{i}_{re.escape(oid)}\b',f'({t})',expr)
            ids=set(re.findall(r'(?<![0-9.eE])[A-Za-z_][A-Za-z0-9_]*',expr))
            ids={i for i in ids if i not in MATH}
            e_ids={i for i in ids if i in est}
            f_ids={i for i in ids if i in allp and i not in est}
            s_ids=ids-est-allp
            if s_ids: c='state-dependent'+('+est' if e_ids else '')+('+fixedpar' if f_ids else '')
            elif not ids: c='numeric'
            elif e_ids and f_ids: c='est+fixedpar'
            elif e_ids: c='estimated'
            else: c='fixed-parameter'
            cats[c]+=1; examples.setdefault(c,(oid,expr[:170]))
    print(f"{name:34s} {dict(cats)}")
    for c,(o,e) in examples.items(): print(f"      {c:22s} e.g. {e}")
