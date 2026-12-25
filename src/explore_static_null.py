
"""How large is chi2(measured = column) of 44 constant stars when the column IS right? (made-up sets of src/c1_pf21.py). Exploratory. -> results/c1_static_null.json"""
import sys, json
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0,str(Path(__file__).resolve().parent))
import c1_static as t, c1_pf21 as q
from c1_pf17b import joint
from c1_postfreeze import _pool
def st(r):
    F,b,p=(np.array([x[j] for x in r]) for j in (1,2,3)); o=[]
    for v in (1,2):
        k=joint(F,b,p,1.0,("time",v)); D=(k["m"]-k["p"])/-1e3; o+=[k["chi_right"],float(np.sqrt((D**2).mean())),k["g"]]
    return o
if __name__=="__main__":
    c=pd.read_csv(t.CAND,dtype={"source_id":"int64"}); c=c[c.passes&(c.bp_rp<1)]
    real=[x for x in _pool(q.real,list(zip(c.source_id,c.bp_rp)),4) if x]; print("real  chi2, rms(D), best multiple per field",np.round(st(real),2))
    S=pd.read_csv(q.ROOT/"data/derived/c1_full_analysis_sample.csv",dtype={"source_id":"int64"}); S=S[(S.phot_g_mean_mag>15)&(S.phot_g_mean_mag<16.5)].source_id.to_numpy(); N=[]
    for k in range(40):
        pick=np.random.default_rng(900+k).choice(S,len(c),replace=False); N.append(st([x for x in _pool(q.fake,[(i,10_000*(k+1)+j) for j,i in enumerate(pick)],4) if x]))
    N=np.array(N); (q.ROOT/"results/c1_static_null.json").write_text(json.dumps({"c1_static_null_sets":len(N),"c1_static_null_chi2_right_max":N[:,[0,3]].max(0).tolist(),"c1_static_null_chi2_right_median":np.median(N[:,[0,3]],0).tolist(),"c1_static_null_chi2_right_real":[st(real)[0],st(real)[3]],"c1_static_null_chi2_right_all":N[:,[0,3]].tolist()},indent=1)); print("made  median",np.round(np.median(N,0),2)); print("made  max",np.round(N.max(0),2)); print("made  min",np.round(N.min(0),2)); print("made sd of best multiple", N[:,[2,5]].std(0).round(3))
    # by brightness and by colour (real)
    g=c.set_index("source_id"); 
    for lab,m in (("G<16.2",g.phot_g_mean_mag<16.2),("G>=16.2",g.phot_g_mean_mag>=16.2),("bluer half",g.bp_rp<g.bp_rp.median()),("redder half",g.bp_rp>=g.bp_rp.median())):
        ids=set(g.index[m]); r=[x for x in real if x[0] in ids]; print(lab,len(r),"best multiple of the column",np.round([st(r)[2],st(r)[5]],2))
