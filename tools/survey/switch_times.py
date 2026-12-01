import libsbml, pandas as pd, os, re, sys
root=sys.argv[1]
for name in sys.argv[2:]:
    d=os.path.join(root,name,'v1'); doc=libsbml.readSBMLFromFile(d+'/model.xml'); m=doc.getModel()
    par=pd.read_csv(d+'/parameters.tsv',sep='\t').set_index('parameterId'); cond=pd.read_csv(d+'/conditions.tsv',sep='\t').set_index('conditionId')
    print('=====',name)
    syms=set()
    def walk(n):
        if n.getType()==libsbml.AST_FUNCTION_PIECEWISE:
            # conditions are children 1,3,...
            for i in range(1,n.getNumChildren(),2):
                for s in re.findall(r'[A-Za-z_][A-Za-z0-9_]*',libsbml.formulaToL3String(n.getChild(i))): syms.add(s)
        for i in range(n.getNumChildren()): walk(n.getChild(i))
    for i in range(m.getNumRules()): walk(m.getRule(i).getMath())
    for i in range(m.getNumReactions()):
        if m.getReaction(i).isSetKineticLaw(): walk(m.getReaction(i).getKineticLaw().getMath())
    for s in sorted(syms):
        if s in ('time','true','false'): continue
        sp=m.getElementBySId(s)
        kind=type(sp).__name__ if sp else '?'
        val = sp.getValue() if sp is not None and hasattr(sp,'getValue') else None
        inpar = s in par.index
        est = bool(par.loc[s,'estimate']) if inpar else None
        nom = par.loc[s,'nominalValue'] if inpar else None
        incond = s in cond.columns
        cv = sorted(set(cond[s].astype(str)))[:5] if incond else None
        print(f"   {s:30s} {kind:10s} sbmlvalue={val} in_parameters={inpar} estimated={est} nominal={nom} condition_col={incond} {cv if incond else ''}")
