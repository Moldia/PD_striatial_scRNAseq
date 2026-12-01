import pandas as pd, re
d='genetics_uk_import/reports_uk/'
x=pd.read_excel(d+'IBB_NBA_WGS_report_May2025.xlsx',sheet_name=None)
def n(s): 
    s=str(s).strip(); m=re.match(r'^([A-Za-z]+)0*(\d+)$',s); return (m.group(1).upper()+m.group(2)) if m else s
g=pd.read_csv('results/04_group_sensitivity/donor_level_groups.csv')
uk=g[g.origin=='UK-BB'].copy(); uk['k']=uk.Subject.map(n)
wgs=set(x['IBB_WGS_list'].brain_bank_id.map(n)); nba=x['IBB_NBA'].assign(k=lambda d:d.mdgap_id.map(n)).set_index('k')
var=x['IBB_WGS_variant_list'].assign(k=lambda d:d.brain_bank_id.map(n))
l=pd.read_excel(d+'LRRK2 mutations cases.xlsx',sheet_name='LRRK2_mutations_case',header=None)
lr={}
for c in l.columns:
    snp,lab=l.iloc[0,c],l.iloc[1,c]
    for v in l.iloc[3:,c].dropna(): lr.setdefault(n(v),{})[snp]=lab.split()[0]
print('prefix WGS', sorted({re.sub(r'\d','',k) for k in wgs}), 'NBA',sorted({re.sub(r'\d','',k) for k in nba.index}), 'LR', sorted({re.sub(r'\d','',k) for k in lr}))
for _,r in uk.iterrows():
    k=r.k; vv=var[var.k==k]
    print(r.Subject,k,r.condition,r.donor_group_revised,r.sex,'WGS' if k in wgs else '-', ('NBA:'+str(nba.loc[k,'mutation_1'])+'/'+str(nba.loc[k,'ancestry'])) if k in nba.index else '-', {a:b for a,b in lr.get(k,{}).items() if b!='homoMajor'} if k in lr else '-', list(vv['Gene.refGene']+':'+vv.Protein_change.astype(str)))
u=pd.read_excel(d+'LRRK2 mutations cases.xlsx',sheet_name='LRRK2 UCL'); print('UCL',sorted(u.brain_bank_id.map(n)) )
u2=pd.read_excel(d+'LRRK2 mutations cases.xlsx',sheet_name='LRRK2'); print('LRRK2 tab',sorted(u2['Case ID'].map(n)))
nb=x['IBB_NBA']; print('NBA n',len(nb), 'GBA1 any', nb.mutation_1.astype(str).str.contains('GBA1').sum(), 'G2019S', (nb.mutation_1=='LRRK2_G2019S_het').sum())
print('NBA PD-prefixed', nb.mdgap_id.str.match(r'^PD\d').sum(), 'PDC', nb.mdgap_id.str.match(r'^PDC').sum(), 'other', (~nb.mdgap_id.str.match(r'^PD')).sum())
w=x['IBB_WGS_list']; print('WGS PD',w.brain_bank_id.str.match(r'^PD\d').sum(),'PDC',w.brain_bank_id.str.match(r'^PDC').sum())
print(var[var['Gene.refGene'].isin(['GBA','LRRK2','SNCA'])].groupby('Gene.refGene').brain_bank_id.nunique())
