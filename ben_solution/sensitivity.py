"""Reproducible preliminary sensitivity analysis of the supplied constant-property model.
Ranges are engineering scenarios, NOT fitted distributions or literature bounds.
See README. Run python run.py from this folder.
"""
import csv,json
from pathlib import Path
from dataclasses import replace
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from SALib.sample import morris as ms, sobol as ss
from SALib.analyze import morris as ma, sobol as sa
from inputs import Design,HOT,COLD
from phe import rate_distributed

NAMES=['nu_scale','re_exponent','Rf_hot','Rf_cold','gap','cold_viscosity','hot_T','hot_flow','plate_k','friction_scale']
BOUNDS=[[.8,1.2],[.60,.70],[0,2/30000],[0,2/10000],[.002,.005],[.7* COLD.mu,1.3*COLD.mu],[85,95],[.85*HOT.m,1.15*HOT.m],[14,19],[.8,1.2]]
PROBLEM={'num_vars':len(NAMES),'names':NAMES,'bounds':BOUNDS}
BASE=np.array([1,.65,1/30000,1/10000,.003,COLD.mu,90,HOT.m,19,1])
OUTPUTS=['T_c_out','Q','dP_h','dP_c']

def evaluate(x,M=10):
    d=replace(Design(),n_plates=59,passes_h=2,passes_c=2,nu_scale=x[0],re_exponent=x[1],R_f_h=x[2],R_f_c=x[3],b=x[4],k_w=x[8],friction_scale=x[9])
    r=rate_distributed(d,replace(HOT,T_in=x[6],m=x[7]),replace(COLD,mu=x[5]),M=M)
    y=np.array([r[k] for k in OUTPUTS])
    if not np.all(np.isfinite(y)): raise ValueError('Nonfinite model output')
    return y

def table(path,rows):
    with open(path,'w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

def run(n=512):
    out=Path('results');out.mkdir(exist_ok=True)
    figdir=Path('figures');figdir.mkdir(exist_ok=True)
    (out/'parameter_ranges.json').write_text(json.dumps({'status':'PROVISIONAL independent uniform scenario ranges; not literature-validated','problem':PROBLEM,'base':BASE.tolist(),'design':{'plates':59,'passes':2},'grid':10,'seed':2026},indent=2))
    rows=[]
    for i,name in enumerate(NAMES):
        h=(BOUNDS[i][1]-BOUNDS[i][0])*.001
        xp=BASE.copy();xm=BASE.copy();xp[i]+=h;xm[i]-=h
        slope=(evaluate(xp)-evaluate(xm))/(2*h)
        for k,v in zip(OUTPUTS,slope):rows.append({'parameter':name,'output':k,'derivative':v,'range_scaled_derivative':v*(BOUNDS[i][1]-BOUNDS[i][0])})
    table(out/'local.csv',rows)
    X=ms.sample(PROBLEM,32,num_levels=4,seed=2026)
    Y=np.array([evaluate(x) for x in X]);np.savez_compressed(out/'morris_samples.npz',X=X,Y=Y)
    rows=[]
    for j,k in enumerate(OUTPUTS):
        a=ma.analyze(PROBLEM,X,Y[:,j],num_levels=4,num_resamples=1000,seed=2026)
        for i,name in enumerate(NAMES): rows.append({'output':k,'parameter':name,**{v:float(a[v][i]) for v in ['mu','mu_star','sigma','mu_star_conf']}})
    table(out/'morris.csv',rows)
    print('Morris complete',flush=True)
    fig,ax=plt.subplots(figsize=(7,4))
    r=[r for r in rows if r['output']=='T_c_out']
    ax.scatter([r['mu_star'] for r in r],[r['sigma'] for r in r])
    for v in r:ax.annotate(v['parameter'],(v['mu_star'],v['sigma']),fontsize=8)
    ax.set(xlabel='Morris mu* (C)',ylabel='Morris sigma (C)',title='Preliminary constant-property sensitivity')
    fig.tight_layout();fig.savefig(figdir/'morris.png',dpi=180);plt.close(fig)
    rows=[];summary={}
    for size in (n//2,n):
        X=ss.sample(PROBLEM,size,calc_second_order=False,seed=2026)
        Y=[]
        for i,x in enumerate(X):
            Y.append(evaluate(x))
            if i%1000==0:print(f'Sobol N={size}: {i}/{len(X)}',flush=True)
        Y=np.array(Y);np.savez_compressed(out/f'sobol_samples_{size}.npz',X=X,Y=Y)
        for j,k in enumerate(OUTPUTS):
            a=sa.analyze(PROBLEM,Y[:,j],calc_second_order=False,num_resamples=1000,seed=2026)
            for i,name in enumerate(NAMES):rows.append({'N':size,'output':k,'parameter':name,**{v:float(a[v][i]) for v in ['S1','ST','S1_conf','ST_conf']}})
        summary[str(size)]={'evaluations':len(X),'fraction_meeting_both_constraints':float(np.mean((Y[:,0]>=70)&(Y[:,2]<=1e5)&(Y[:,3]<=1e5))),'note':'Fraction across structured sensitivity samples, not an operating reliability estimate.'}
    table(out/'sobol.csv',rows);(out/'sensitivity_summary.json').write_text(json.dumps(summary,indent=2))
    fig,axes=plt.subplots(2,2,figsize=(11,7))
    for ax,k in zip(axes.flat,OUTPUTS):
        r=[v for v in rows if v['N']==n and v['output']==k];idx=np.arange(len(r))
        ax.barh(idx-.17,[v['S1'] for v in r],.34,xerr=[v['S1_conf'] for v in r],label='S1')
        ax.barh(idx+.17,[v['ST'] for v in r],.34,xerr=[v['ST_conf'] for v in r],label='ST')
        ax.set(yticks=idx,yticklabels=NAMES,xlabel='Sobol index',title=k);ax.legend(fontsize=8)
    fig.suptitle(f'Preliminary constant-property analysis: N={n}; 95% bootstrap intervals')
    fig.tight_layout();fig.savefig(figdir/'sobol.png',dpi=180);plt.close(fig)
    # Grid check includes representative sensitivity samples, not just base case.
    checks=[]
    for i,x in enumerate(np.vstack([BASE,X[:8]])):
        y10=evaluate(x,10);y80=evaluate(x,80)
        checks.append({'case':i,'max_relative_change':float(np.max(np.abs(y10-y80)/np.maximum(np.abs(y80),1e-12))),'outlet_change_C':float(abs(y10[0]-y80[0]))})
    table(out/'sensitivity_grid_check.csv',checks)

if __name__=='__main__': run()
