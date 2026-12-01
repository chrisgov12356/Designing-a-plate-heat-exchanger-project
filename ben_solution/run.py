"""Run Ben's verification, design search, plots and sensitivity analysis."""
import os,json,csv
from pathlib import Path
from dataclasses import replace
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
os.chdir(Path(__file__).resolve().parent)
from inputs import Design
from phe import rate_distributed
from design_search import smallest_design,sweep_plot
import test_model
import sensitivity

def main():
    Path('results').mkdir(exist_ok=True)
    checks=[]
    for name in sorted(dir(test_model)):
        if name.startswith('test_'):
            getattr(test_model,name)();checks.append(name);print('PASS',name,flush=True)
    Path('results/verification.json').write_text(json.dumps({'passed':checks},indent=2))
    rows=[]
    for p,n,r,ok in smallest_design():
        fine=rate_distributed(replace(Design(),n_plates=n,passes_h=p,passes_c=p),M=160)
        rows.append({'passes':p,'plates':n,**{k:float(fine[k]) for k in ['Q','T_c_out','T_h_out','dP_h','dP_c','balance_error']}})
    with open('results/designs.csv','w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    print(rows,flush=True)
    sweep_plot();plt.close('all')
    r=rate_distributed(Design());fig,ax=plt.subplots(figsize=(7,4))
    for t,k in zip(r['T'],r['kind']):ax.plot(r['x'],t,color='tab:red' if k=='h' else 'tab:blue')
    ax.set(xlabel='Position (m)',ylabel='Temperature (C)',title='Capstone 13-plate design')
    fig.tight_layout();fig.savefig('figures/temperature_profiles.png',dpi=180);plt.close(fig)
    import check_minimum
    sensitivity.run()
    import generate_report

if __name__=='__main__':main()
