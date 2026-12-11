from pathlib import Path
D = Path(__file__).resolve().parents[2] / 'benchmarks' / 'results' / 'revision'
import pandas as pd, numpy as np, json
r=pd.read_csv(D / 'ml' / 'repeat_mae.csv'); f=pd.read_csv(D / 'ml' / 'fold_mae.csv')
tab=r.pivot_table(index='representation',columns='scheme',values='MAE',aggfunc=['mean','std']).round(3)
order=['Mean','D/A one-hot','General','Chalcogen-aware (19)','Elemental (9)','Local environment (6)','Physical (12)','General + elemental','General + conjugation','General + local','General + elemental + local','General + physical','Combined (40)','Combined + physical']
m=r.pivot_table(index='representation',columns='scheme',values='MAE',aggfunc='mean').loc[order,['inchikey','donor','acceptor','grid']]
s=r.pivot_table(index='representation',columns='scheme',values='MAE',aggfunc='std').loc[order,['inchikey','donor','acceptor','grid']]
out=m.round(3).astype(str)+' ± '+s.round(3).astype(str)
print(out.to_string())
# paired differences vs General, per repeat
W=r.pivot_table(index=['scheme','repeat'],columns='representation',values='MAE')
res={}
for rep in order[3:]+['D/A one-hot']:
    d=(W[rep]-W['General']).groupby(level=0)
    res[rep]={sc:{'mean':round(float(g.mean()),3),'sd':round(float(g.std()),3),'min':round(float(g.min()),3),'max':round(float(g.max()),3)} for sc,g in d}
pairs={}
for a,b in [('Combined (40)','General'),('Chalcogen-aware (19)','General'),('Combined (40)','D/A one-hot'),('General + elemental','General'),('General + local','General'),('General + conjugation','General'),('General + physical','General'),('Combined + physical','Combined (40)')]:
    d=f[f'MAE {a}']-f[f'MAE {b}']
    pairs[f'{a} - {b}']={sc:{'fold_mean':round(float(g.mean()),3),'share_folds_better':round(float((g<0).mean()),3),'n_folds':int(len(g))} for sc,g in d.groupby(f.scheme)}
sizes=f.groupby('scheme')[['n_train','n_val']].agg(['mean','min','max']).round(0)
print(sizes)
json.dump({'table':out.to_dict(),'paired_vs_general_per_repeat':res,'fold_pairs':pairs,'sizes':sizes.to_string()},open(D / 'ml_summary.json','w'),indent=1)
print(json.dumps(res,indent=0)[:3500]); print(json.dumps(pairs,indent=0))
