import libsbml, sys, os, re
root = sys.argv[1]
names = sys.argv[2:]
for name in names:
    doc = libsbml.readSBMLFromFile(os.path.join(root,name,'v1','model.xml')); m = doc.getModel()
    print('=====', name)
    def show(where, ast):
        s = libsbml.formulaToL3String(ast)
        if 'piecewise' in s:
            print(' ', where, ':', s[:400])
    for i in range(m.getNumRules()):
        r = m.getRule(i); show(f'rule {r.getVariable()}', r.getMath())
    for i in range(m.getNumReactions()):
        r = m.getReaction(i)
        if r.isSetKineticLaw(): show(f'rxn {r.getId()}', r.getKineticLaw().getMath())
    for i in range(m.getNumInitialAssignments()):
        ia = m.getInitialAssignment(i); show(f'ia {ia.getSymbol()}', ia.getMath())
    for i in range(m.getNumFunctionDefinitions()):
        f = m.getFunctionDefinition(i); show(f'fn {f.getId()}', f.getMath())
    for i in range(m.getNumEvents()):
        e = m.getEvent(i)
        print('  EVENT', e.getId(), 'trig=', libsbml.formulaToL3String(e.getTrigger().getMath()), 'init=',e.getTrigger().getInitialValue(),'pers=',e.getTrigger().getPersistent(),
              'delay=', libsbml.formulaToL3String(e.getDelay().getMath()) if e.isSetDelay() else None)
        for ea in e.getListOfEventAssignments(): print('     ', ea.getVariable(), '=', libsbml.formulaToL3String(ea.getMath()))
    for i in range(m.getNumRules()):
        r = m.getRule(i)
        if r.isRate(): print('  RATE RULE', r.getVariable(), '=', libsbml.formulaToL3String(r.getMath())[:150])
