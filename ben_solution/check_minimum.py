import sys,json
from dataclasses import replace
from pathlib import Path
import os
os.chdir(Path(__file__).resolve().parent)
from inputs import Design,HOT,COLD
from phe import channel_layout,pressure_drop,rate_distributed
cases=[]
for n in range(3,50):
 for p in range(1,(n-1)//2+1):
  d=replace(Design(),n_plates=n,passes_h=p,passes_c=p)
  kinds,ps,_=channel_layout(d)
  drops=[sum(pressure_drop(s,d,1,sum(k==kind and v==q for k,v in zip(kinds,ps))) for q in range(p)) for kind,s in [('h',HOT),('c',COLD)]]
  if max(drops)>1e5:continue
  r=rate_distributed(d,M=80)
  if r['T_c_out']>=70:cases.append({'plates':n,'passes':p,'T_c_out':r['T_c_out'],'dP_h':drops[0],'dP_c':drops[1]})
print(cases)
Path('results/minimality_check.json').write_text(json.dumps({'scope':'all integer plate counts 3..49 and every equal-pass count with nonempty passes','feasible':cases},indent=2))
