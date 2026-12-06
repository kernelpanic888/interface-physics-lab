"""FIP-52. Joint confidence bounds for a fixed four-circuit comparison."""
import json
import sys
from pathlib import Path
import numpy as np
from rudinger_counts import read_counts

root=Path(__file__).resolve().parent
sha,member,delays,counts=read_counts(Path(sys.argv[1]))
pairs={"final_y":("xxy","y"),"direct":("xx","")}
D=len(delays)
assert D==len(set(delays))==39
records={}
per_delay={}
for label,(a,b) in pairs.items():
    after,before=counts[a],counts[b]
    na,nb=after.sum(axis=1),before.sum(axis=1)
    changes=after[:,0]/na-before[:,0]/nb
    weights=1/na+1/nb
    avg=float(changes.mean())
    radius=np.sqrt(np.log(80)*weights.sum()/2)/D
    local=np.sqrt(np.log(80*D)*weights/2)
    lo,hi=changes-local,changes+local
    leave=(D*avg-changes)/(D-1)
    per_delay[label]=((lo>=-.05)&(hi<=.05)) if label=="final_y" else hi<-.25
    records[label]=dict(after=a,before=b,mean=avg,interval=[avg-radius,avg+radius],
                        changes=changes.tolist(),range=[min(changes),max(changes)],
                        leave_one_out=[min(leave),max(leave)],local_low=lo.tolist(),local_high=hi.tolist(),
                        point_pass=int(sum(abs(changes)<=.05 if label=="final_y" else changes<-.25)))
a,b=(records[k]["interval"] for k in ("final_y","direct"))
result=dict(sha=sha,member=member,delays=delays,counts={w:counts[w].tolist() for p in pairs.values() for w in p},records=records,
            joint_mean=bool(a[0]>=-.05 and a[1]<=.05 and b[1]<-.25),
            joint_individual=int(sum(per_delay["final_y"]&per_delay["direct"])))
for k,r in records.items():
    print(k,{key:r[key] for key in ("mean","interval","range","leave_one_out","point_pass")})
print("joint",result["joint_mean"],result["joint_individual"],"totals",np.unique([counts[w].sum(axis=1) for p in pairs.values() for w in p]))
(root/"joint_transmon_witness.json").write_text(json.dumps(result,indent=2)+"\n")
