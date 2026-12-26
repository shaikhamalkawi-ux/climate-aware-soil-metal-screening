"""Local CSV assay planner. CSV header id,mag,metal1,metal2,...; entire panel blank or positive finite.
Plan only (never fetch data). For audited stopping use certificate() in assay_audit.py on
pre-audit masked array and genuinely uniform random audit panels, no more than five checkpoints.
"""
import argparse,csv,json
import numpy as np
from assay_audit import next_batch,k_for,STAGES
def read_csv(path):
    with open(path,newline='',encoding='utf-8-sig') as f:
        r=csv.DictReader(f);assert r.fieldnames[:2]==['id','mag'] and len(r.fieldnames)>2
        fields=r.fieldnames[2:];rows=list(r)
    ids=[r['id'] for r in rows];assert len(set(ids))==len(ids) and all(ids)
    mag=np.array([float(r['mag']) for r in rows]);y=np.array([[float(r[c]) if r[c].strip() else np.nan for c in fields] for r in rows])
    assert np.isfinite(mag).all() and ((np.isnan(y).all(1))|(np.isfinite(y).all(1)&(y>0).all(1))).all()
    return ids,mag,y
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('csv');p.add_argument('--budget',type=float,choices=STAGES,default=.25);p.add_argument('--policy',choices=['adaptive','magnetic','audit_adaptive','audit_magnetic'],default='audit_adaptive');args=p.parse_args()
    ids,mag,y=read_csv(args.csv);k=k_for(len(ids),args.budget);b,a=next_batch(mag,y,k,args.policy.endswith('adaptive'),args.policy.startswith('audit'))
    print(json.dumps(dict(assay_ids=[ids[i] for i in b],fresh_uniform_audit_count=a,budget_count=k,observed_count=int(np.isfinite(y).all(1).sum()),note='Reveal selected batch first, then draw the fresh uniform audit from remaining rows. A pilot-only plan must be completed before re-planning.'),indent=2))
