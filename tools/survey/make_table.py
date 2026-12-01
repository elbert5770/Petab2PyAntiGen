"""Appendix table of docs/SURVEY_events_noise.md: one row per PEtab benchmark problem.
usage: python tools/survey/make_table.py <petab-benchmark-problems/problems> > table.md
The two hand-assigned columns (DISC, NOISE) are the classification the survey text explains."""
import os, sys, libsbml, pandas as pd

DISC = {  # runtime discontinuity class
 "Alkan_SciSignal2018": "flag (SN38>0, per condition)", "Beer_MolBioSystems2014": "time step, ESTIMATED tau (19)",
 "Brannmark_JBC2010": "time step, condition times", "Chen_MSB2009": "time step, fixed, sine-smoothed",
 "Fujita_SciSignal2010": "ramp + cutoff, condition time", "Giordano_Nature2020": "piecewise-constant params, fixed times",
 "Isensee_JCB2018": "time step x8, condition times", "Liu_IFACPapersOnLine2025": "STATE event (U<1e-8)",
 "Oliveira_NatCommun2021": "time step, ESTIMATED t_1,t_2", "Raimundez_PCB2020": "time step at t=0",
 "Smith_BMCSystBiol2013": "time events + STATE kink", "Weber_BMC2015": "time step, condition times",
 "Boehm_JProteomeRes2014": "smooth time input", "Fiedler_BMCSystBiol2016": "smooth time input"}
NOISE = {
 "Alkan_SciSignal2018": "N1 fixed params", "Armistead_CellDeathDis2024": "N4 sd*y", "Bachmann_MSB2011": "N2 est, groups",
 "Beer_MolBioSystems2014": "N2 est, groups", "Bertozzi_PNAS2020": "N2 est, groups", "Blasi_CellSystems2016": "N2 est, single",
 "Boehm_JProteomeRes2014": "N2 est, groups", "Borghans_BiophysChem1997": "N2 est, single", "Brannmark_JBC2010": "N2 est, groups",
 "Bruno_JExpBot2016": "N1 per-point numbers", "Chen_MSB2009": "N1 per-point numbers", "Crauste_CellSystems2017": "N1 per-point numbers",
 "Elowitz_Nature2000": "N2 est, single", "Fiedler_BMCSystBiol2016": "N3 est, structured", "Froehlich_CellSystems2018": "N1 constant",
 "Fujita_SciSignal2010": "N1 per-point numbers", "Giordano_Nature2020": "N2 est, groups", "Isensee_JCB2018": "N3 est, structured",
 "Lang_PLOSComputBiol2024": "N4 a+b*y", "Laske_PLOSComputBiol2019": "N3 est, structured", "Liu_IFACPapersOnLine2025": "N4 sqrt(a^2+(b*y)^2)",
 "Lucarelli_CellSystems2018": "N2 est + fixed mix", "Okuonghae_ChaosSolitonsFractals2020": "N2 est, groups", "Oliveira_NatCommun2021": "N1 fixed params",
 "Perelson_Science1996": "N2 est, single", "Rahman_MBS2016": "N1 constant", "Raia_CancerResearch2011": "N4 a+b*y",
 "Raimundez_PCB2020": "N1 constant per observable", "SalazarCavazos_MBoC2020": "N1 per-point numbers", "Schwen_PONE2014": "N2 est, groups",
 "Smith_BMCSystBiol2013": "N1 constant", "Sneyd_PNAS2002": "N2 est, single", "Weber_BMC2015": "N2 est + fixed mix",
 "Zhao_QuantBiol2020": "N2 est, groups", "Zheng_PNAS2012": "N2 est, single"}

root = sys.argv[1]
print("| problem | species / reactions | conditions | est. params | obs. rows | discontinuity | noise class | log obs | pre-eq | time=inf |")
print("|---|---|---|---|---|---|---|---|---|---|")
for n in sorted(os.listdir(root)):
    d = os.path.join(root, n, "v1")
    if not os.path.isdir(d): continue
    m = libsbml.readSBMLFromFile(d + "/model.xml").getModel()
    par = pd.read_csv(d + "/parameters.tsv", sep="\t"); obs = pd.read_csv(d + "/observables.tsv", sep="\t")
    meas = pd.read_csv(d + "/measurements.tsv", sep="\t"); cond = pd.read_csv(d + "/conditions.tsv", sep="\t")
    tr = obs["observableTransformation"].fillna("lin") if "observableTransformation" in obs else pd.Series(["lin"])
    logs = ",".join(sorted(set(tr) - {"lin"})) or ""
    pre = "yes" if "preequilibrationConditionId" in meas and meas["preequilibrationConditionId"].notna().any() else ""
    inf = "yes" if meas["time"].astype(str).str.contains("inf").any() else ""
    print(f"| {n} | {m.getNumSpecies()} / {m.getNumReactions()} | {len(cond)} | {int((par.estimate == 1).sum())} | {len(meas)} | "
          f"{DISC.get(n, '-')} | {NOISE[n]} | {logs} | {pre} | {inf} |")
