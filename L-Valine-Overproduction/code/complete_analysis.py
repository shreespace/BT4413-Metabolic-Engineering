# Portable adaptation of the recovered November 2026 script.
import cobra
import csv
import os
import argparse
from pathlib import Path
from itertools import combinations
from cobra.flux_analysis import moma, single_gene_deletion

ROOT = Path(__file__).resolve().parents[1]
parser = argparse.ArgumentParser(description="Run the BT4413 L-valine analysis.")
parser.add_argument("--model", type=Path, default=ROOT / "models" / "iJR904.xml")
parser.add_argument("--out", type=Path, default=ROOT / "rerun_results")
args = parser.parse_args()
MODEL = str(args.model.resolve())
OUT = str(args.out.resolve())
if not Path(MODEL).is_file():
    parser.error("Missing SBML model. See models/README.md for the iJR904 download.")

os.makedirs(OUT, exist_ok=True)

def load_model():
    model = cobra.io.read_sbml_model(MODEL)
    model.solver = "glpk"
    model.objective = "BIOMASS_Ecoli"
    # Conditions documented in the final report. Keep all other medium bounds.
    model.reactions.get_by_id("EX_glc__D_e").bounds = (-10, 0)
    model.reactions.get_by_id("EX_o2_e").bounds = (-20, 0)
    model.reactions.get_by_id("EX_val__L_e").lower_bound = 0
    return model

def save_csv(filename, headers, rows):
    with open(os.path.join(OUT, filename), 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(headers)
        w.writerows(rows)

def log(text=''):
    print(text)
    with open(os.path.join(OUT,'final_results.txt'),'a') as f:
        f.write(str(text) + '\n')

open(os.path.join(OUT,'final_results.txt'),'w').close()

GENES = {
    'aceE':'b0114',
    'aceF':'b0115',
    'lpd':'b0116',
    'pfkA':'b3916',
    'pfkB':'b1723',
    'mdh':'b3236',
    'tpiA':'b3919'
}

TARGET_GROWTH = 0.35
TARGET_VALINE = 0.17

log('BT4413: COMPLETE L-VALINE ANALYSIS')
log('Model: iJR904')
log('Solver: GLPK through COBRApy')
log('MOMA: Linear MOMA')
log('')

# ------------------------------------------------------------
# 3. WILD-TYPE FBA
# ------------------------------------------------------------

m = load_model()
wt = m.optimize()

log('SECTION 1: WILD-TYPE FBA')
log('Status: ' + wt.status)
log('Growth: ' + str(wt.objective_value))
log('Glucose uptake: ' + str(-wt.fluxes['EX_glc__D_e']))
log('Oxygen uptake: ' + str(-wt.fluxes['EX_o2_e']))
log('Valine secretion: ' + str(wt.fluxes['EX_val__L_e']))
log('')

save_csv('wild_type_FBA.csv',
 ['Status','Growth','Glucose_uptake','Oxygen_uptake','Valine_secretion'],
 [[wt.status,wt.objective_value,
  -wt.fluxes['EX_glc__D_e'],
  -wt.fluxes['EX_o2_e'],
  wt.fluxes['EX_val__L_e']]])

# ------------------------------------------------------------
# 4. SINGLE GENE DELETION: GROWTH SCREEN
# ------------------------------------------------------------

m = load_model()
gene_ids = list(GENES.values())
deletion = single_gene_deletion(m,gene_ids)

single_growth = []
for _, row in deletion.iterrows():
    gid = next(iter(row['ids']))
    name = next(k for k,v in GENES.items() if v == gid)
    single_growth.append([name,gid,row['growth']])

save_csv('single_knockout_growth.csv',
 ['Gene','Gene_ID','Growth'],single_growth)

log('SECTION 2: SINGLE KNOCKOUT GROWTH SCREEN')
for r in single_growth:
    log(str(r))
log('')

# ------------------------------------------------------------
# 5. SINGLE KNOCKOUT FBA: MAXIMUM VALINE
# ------------------------------------------------------------

single_fba = []
for name,gid in GENES.items():
    m = load_model()
    with m:
        m.genes.get_by_id(gid).knock_out()
        m.reactions.get_by_id('BIOMASS_Ecoli').lower_bound = TARGET_GROWTH
        m.objective = 'EX_val__L_e'
        s = m.optimize()
        if s.status == 'optimal':
            single_fba.append([name,gid,s.status,
                s.fluxes['BIOMASS_Ecoli'],
                s.fluxes['EX_val__L_e']])
        else:
            single_fba.append([name,gid,s.status,None,None])

save_csv('single_knockout_FBA_valine.csv',
 ['Gene','Gene_ID','Status','Growth','Valine_secretion'],single_fba)

log('SECTION 3: SINGLE KNOCKOUT FBA VALINE MAXIMIZATION')
for r in single_fba:
    log(str(r))
log('')

# ------------------------------------------------------------
# 6. WILD-TYPE REFERENCE FOR LINEAR MOMA
# ------------------------------------------------------------

reference_model = load_model()
reference_model.objective = 'BIOMASS_Ecoli'
reference = reference_model.optimize()

log('SECTION 4: LINEAR MOMA SCREEN')
log('Wild-type reference growth: ' + str(reference.objective_value))
log('')

# ------------------------------------------------------------
# 7. SINGLE KNOCKOUT MOMA
# ------------------------------------------------------------

single_moma = []
for name,gid in GENES.items():
    m = load_model()
    with m:
        m.genes.get_by_id(gid).knock_out()
        s = moma(m,solution=reference,linear=True)
        if s.status == 'optimal':
            single_moma.append([name,gid,s.status,
                s.fluxes['BIOMASS_Ecoli'],
                s.fluxes['EX_val__L_e']])
        else:
            single_moma.append([name,gid,s.status,None,None])

save_csv('single_knockout_MOMA.csv',
 ['Gene','Gene_ID','Status','Growth','Valine_secretion'],single_moma)

log('Single knockout MOMA results:')
for r in single_moma:
    log(str(r))
log('')

# ------------------------------------------------------------
# 8. DOUBLE KNOCKOUT MOMA: ALL 21 COMBINATIONS
# ------------------------------------------------------------

double_moma = []
for pair in combinations(list(GENES.items()),2):
    (name1,gid1),(name2,gid2) = pair
    m = load_model()
    with m:
        m.genes.get_by_id(gid1).knock_out()
        m.genes.get_by_id(gid2).knock_out()
        s = moma(m,solution=reference,linear=True)
        if s.status == 'optimal':
            double_moma.append([name1+' + '+name2,
                gid1+' + '+gid2,s.status,
                s.fluxes['BIOMASS_Ecoli'],
                s.fluxes['EX_val__L_e']])
        else:
            double_moma.append([name1+' + '+name2,
                gid1+' + '+gid2,s.status,None,None])

save_csv('double_knockout_MOMA.csv',
 ['Knockout','Gene_IDs','Status','Growth','Valine_secretion'],double_moma)

log('SECTION 5: DOUBLE KNOCKOUT MOMA SCREEN')
for r in double_moma:
    log(str(r))
log('')

# ------------------------------------------------------------
# 9. VALIDATE BEST DOUBLE KNOCKOUT
# ------------------------------------------------------------

m = load_model()
with m:
    m.genes.get_by_id('b0116').knock_out()
    m.genes.get_by_id('b3919').knock_out()
    best = moma(m,solution=reference,linear=True)

log('SECTION 6: BEST DOUBLE KNOCKOUT VALIDATION')
log('Candidate: Delta lpd + Delta tpiA')
log('Status: ' + best.status)
log('Growth: ' + str(best.fluxes['BIOMASS_Ecoli']))
log('Valine secretion: ' + str(best.fluxes['EX_val__L_e']))
log('')

pathway_ids = ['ACLS','KARA1','DHAD1','DHAD2',
               'VPAMTr','VALTA','VALt2r','PDH',
               'AKGDH','GLYCL','TPI']
pathway_rows = []
for rid in pathway_ids:
    if rid in m.reactions:
        pathway_rows.append([rid,best.fluxes[rid]])

save_csv('double_knockout_pathway_fluxes.csv',
 ['Reaction','Flux'],pathway_rows)

uptake_rows = []
for r in m.exchanges:
    flux = best.fluxes[r.id]
    if flux < -1e-7:
        uptake_rows.append([r.id,-flux])

save_csv('double_knockout_nutrient_uptake.csv',
 ['Exchange_reaction','Uptake'],uptake_rows)

log('Pathway fluxes:')
for r in pathway_rows:
    log(str(r))
log('Nutrient uptake:')
for r in uptake_rows:
    log(str(r))
log('')

# ------------------------------------------------------------
# 10. FBA TARGET FEASIBILITY
# ------------------------------------------------------------

feasibility = []
for label,genes in [('Wild type',[]),
                    ('Delta lpd + Delta tpiA',['b0116','b3919'])]:
    m = load_model()
    with m:
        for gid in genes:
            m.genes.get_by_id(gid).knock_out()
        m.reactions.get_by_id('BIOMASS_Ecoli').lower_bound = TARGET_GROWTH
        m.reactions.get_by_id('EX_val__L_e').lower_bound = TARGET_VALINE
        m.objective = 'BIOMASS_Ecoli'
        s = m.optimize()
        if s.status == 'optimal':
            feasibility.append([label,s.status,
                s.fluxes['BIOMASS_Ecoli'],
                s.fluxes['EX_val__L_e'],
                -s.fluxes['EX_glc__D_e']])
        else:
            feasibility.append([label,s.status,None,None,None])

save_csv('target_feasibility.csv',
 ['Strain','Status','Growth','Valine_secretion','Glucose_uptake'],feasibility)

log('SECTION 7: TARGET FEASIBILITY')
for r in feasibility:
    log(str(r))
log('')

# ------------------------------------------------------------
# 11. FBA PRODUCTION-GROWTH TRADE-OFF
# ------------------------------------------------------------

targets = [0.17,0.25,0.50,0.75,1.00]
pareto = []
for label,genes in [('Wild type',[]),
                    ('Delta lpd + Delta tpiA',['b0116','b3919'])]:
    for target in targets:
        m = load_model()
        with m:
            for gid in genes:
                m.genes.get_by_id(gid).knock_out()
            m.reactions.get_by_id('BIOMASS_Ecoli').lower_bound = TARGET_GROWTH
            m.reactions.get_by_id('EX_val__L_e').lower_bound = target
            m.objective = 'BIOMASS_Ecoli'
            s = m.optimize()
            growth = s.fluxes['BIOMASS_Ecoli'] if s.status == 'optimal' else None
            pareto.append([label,target,s.status,growth])

save_csv('FBA_production_growth_tradeoff.csv',
 ['Strain','Valine_target','Status','Growth'],pareto)

log('SECTION 8: FBA PRODUCTION-GROWTH TRADE-OFF')
for r in pareto:
    log(str(r))
log('')

# ------------------------------------------------------------
# 12. MAXIMUM VALINE SECRETION COMPARISON
# ------------------------------------------------------------

max_results = []
for label,genes in [('Wild type',[]),
                    ('Delta lpd + Delta tpiA',['b0116','b3919'])]:
    m = load_model()
    with m:
        for gid in genes:
            m.genes.get_by_id(gid).knock_out()
        m.reactions.get_by_id('BIOMASS_Ecoli').lower_bound = TARGET_GROWTH
        m.objective = 'EX_val__L_e'
        s = m.optimize()
        max_results.append([label,s.status,
            s.fluxes['BIOMASS_Ecoli'] if s.status == 'optimal' else None,
            s.fluxes['EX_val__L_e'] if s.status == 'optimal' else None])

save_csv('maximum_valine_FBA.csv',
 ['Strain','Status','Growth','Maximum_valine'],max_results)

log('SECTION 9: MAXIMUM VALINE FBA')
for r in max_results:
    log(str(r))
log('')
log('ANALYSIS COMPLETED SUCCESSFULLY')
