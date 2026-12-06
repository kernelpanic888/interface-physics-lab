"""Descriptive checks after frozen FIP-06 analysis."""
import collections,hashlib,json,zipfile
import numpy as np
import qpt_geometry_audit as q
def run():
    rows=json.load(open(q.ROOT/'qpt_geometry_audit.json'))['groups']
    files=[p for r in rows for p in r['paths']]
    hs=collections.defaultdict(list)
    with zipfile.ZipFile(q.ZIP) as z:
        for p in files:hs[hashlib.sha256(z.read(p)).hexdigest()].append(p)
    alt=[]
    for r in rows:
        if '%f2' not in r['gate']:continue
        y=np.array(r['full']['output']);G=q.target(r['gate'])
        def rmse(t):return float(np.sqrt(np.mean(np.sum((y-q.X@t.T)**2,axis=1))))
        alt.append(dict(subset=r['subset'],variant=r['variant'],gate=r['gate'],positive=rmse(G),negative=rmse(G.T)))
    return {'schema':1,'duplicate_file_groups':[v for v in hs.values() if len(v)>1],
        'out_of_range_files':sum(x['outside_count']>0 for r in rows for x in r['probability_limits']),
        'out_of_range_values':sum(x['outside_count'] for r in rows for x in r['probability_limits']),
        'out_of_range_min':min(x['min'] for r in rows for x in r['probability_limits']),
        'out_of_range_max':max(x['max'] for r in rows for x in r['probability_limits']),
        'mean_output_radii_above_one':sum(x>1 for r in rows for x in r['full']['radii']),
        'max_mean_output_radius':max(x for r in rows for x in r['full']['radii']),
        'affine_wins_over_rotation_both':sum(all(r[s]['heldout_rmse']['affine']<r[s]['heldout_rmse']['rotation'] for s in ['even_train','odd_train']) for r in rows),
        'affine_wins_over_rotation_per_split':sum(r[s]['heldout_rmse']['affine']<r[s]['heldout_rmse']['rotation'] for r in rows for s in ['even_train','odd_train']),
        'criteria_all_rows':sum(r['full']['criteria'] for r in rows),
        'criteria_even':sum(r['even_train']['criteria'] for r in rows),
        'criteria_odd':sum(r['odd_train']['criteria'] for r in rows),
        'quarter_turn_sign_sensitivity':alt}
if __name__=='__main__':print(json.dumps(run(),indent=2))
