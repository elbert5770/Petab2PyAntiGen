import libsbml, sys, os, json, re
root = sys.argv[1]
out = {}
def walk(node, f):
    f(node)
    for i in range(node.getNumChildren()):
        walk(node.getChild(i), f)
for name in sorted(os.listdir(root)):
    p = os.path.join(root, name, 'v1', 'model.xml')
    if not os.path.exists(p): continue
    doc = libsbml.readSBMLFromFile(p)
    m = doc.getModel()
    info = dict(level=f"L{doc.getLevel()}V{doc.getVersion()}", species=m.getNumSpecies(), reactions=m.getNumReactions(),
                events=m.getNumEvents(), rules=m.getNumRules(), funcdefs=m.getNumFunctionDefinitions(),
                rate_rules=0, alg_rules=0, assign_rules=0, piecewise_sites=[], other_discont=set(), time_in=[], ev=[], init_assign=m.getNumInitialAssignments(),
                constraints=m.getNumConstraints(), delays=0)
    for i in range(m.getNumRules()):
        r = m.getRule(i)
        if r.isRate(): info['rate_rules']+=1
        elif r.isAlgebraic(): info['alg_rules']+=1
        else: info['assign_rules']+=1
    def scan(ast, where):
        if ast is None: return
        def f(n):
            t = n.getType()
            if t == libsbml.AST_FUNCTION_PIECEWISE:
                info['piecewise_sites'].append(where)
            elif t in (libsbml.AST_FUNCTION_DELAY,):
                info['delays']+=1
            elif t == libsbml.AST_FUNCTION and n.getName() in ('piecewise','delay'):
                info['piecewise_sites'].append(where+'(fn)')
            elif t in (libsbml.AST_FUNCTION_ABS, libsbml.AST_FUNCTION_CEILING, libsbml.AST_FUNCTION_FLOOR) :
                info['other_discont'].add(n.getName() or str(t))
            elif t == libsbml.AST_FUNCTION and n.getName() in ('max','min','heaviside','sign','round'):
                info['other_discont'].add(n.getName())
        walk(ast, f)
    for i in range(m.getNumRules()):
        r = m.getRule(i); kind = 'rate' if r.isRate() else ('alg' if r.isAlgebraic() else 'assign')
        scan(r.getMath(), f'rule:{kind}')
    for i in range(m.getNumReactions()):
        r = m.getReaction(i)
        if r.isSetKineticLaw(): scan(r.getKineticLaw().getMath(), 'reaction')
    for i in range(m.getNumFunctionDefinitions()):
        scan(m.getFunctionDefinition(i).getMath(), 'funcdef')
    for i in range(m.getNumInitialAssignments()):
        scan(m.getInitialAssignment(i).getMath(), 'initassign')
    for i in range(m.getNumEvents()):
        e = m.getEvent(i)
        trig = libsbml.formulaToL3String(e.getTrigger().getMath()) if e.isSetTrigger() else None
        d = libsbml.formulaToL3String(e.getDelay().getMath()) if e.isSetDelay() else None
        pr = libsbml.formulaToL3String(e.getPriority().getMath()) if e.isSetPriority() else None
        asg = [(ea.getVariable(), libsbml.formulaToL3String(ea.getMath())) for ea in e.getListOfEventAssignments()]
        tr = e.getTrigger()
        info['ev'].append(dict(id=e.getId(), trigger=trig, delay=d, priority=pr, initialValue=tr.getInitialValue() if tr else None,
                              persistent=tr.getPersistent() if tr else None, useValuesFromTriggerTime=e.getUseValuesFromTriggerTime(), assigns=asg))
    info['other_discont']=sorted(info['other_discont'])
    from collections import Counter
    info['piecewise_sites']=dict(Counter(info['piecewise_sites']))
    out[name]=info
json.dump(out, open(sys.argv[2],'w'), indent=1, default=str)
for k,v in out.items():
    print(f"{k:32s} {v['level']} sp={v['species']:4d} rx={v['reactions']:4d} ev={v['events']:3d} rate={v['rate_rules']:3d} alg={v['alg_rules']} pw={v['piecewise_sites']} other={v['other_discont']} delay={v['delays']}")
