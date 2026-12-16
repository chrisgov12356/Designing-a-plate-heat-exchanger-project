from pathlib import Path
import csv,json
root=Path(__file__).resolve().parent
rows=list(csv.DictReader((root/'results/sobol.csv').open()))
main=sorted([r for r in rows if r['N']=='512' and r['output']=='T_c_out'],key=lambda r:float(r['ST']),reverse=True)
lines=[]
for r in main:
    lines.append(r['parameter'].replace('_',r'\_')+f" & {float(r['S1']):.3f} & {float(r['S1_conf']):.3f} & {float(r['ST']):.3f} & {float(r['ST_conf']):.3f}"+r' \\')
body=r'''% Requires graphicx and booktabs in the parent report preamble.
\section{Design search and preliminary sensitivity analysis}
The design objective was to minimize the number of plates while achieving a miscella outlet temperature of at least $70\,^{\circ}\mathrm{C}$ and pressure drops no greater than $100\,\mathrm{kPa}$ on each side. The supplied constant-property distributed model was used. The search considered odd plate counts and equal pass numbers on the two sides. These results do not validate unequal-pass configurations or temperature-dependent properties.

\subsection{Design enumeration and verification}
For each pass arrangement, plate counts were enumerated in ascending order. A design was accepted only when both thermal and hydraulic constraints were satisfied. This corrects the original search, which stopped after the first thermal-only solution. Pressure drops were evaluated by summing individual pass losses using the actual number of channels in each pass; this matters when channels cannot be divided evenly among passes.

\begin{table}[ht]
\centering
\caption{Smallest feasible designs for each of the first three equal-pass arrangements. Thermal results use 160 cells per channel.}
\begin{tabular}{rrrrrr}
\toprule
Passes & Plates & Duty (kW) & $T_{c,out}$ ($^{\circ}$C) & $\Delta P_h$ (kPa) & $\Delta P_c$ (kPa)\\
\midrule
1 & 111 & 1163.68 & 70.032 & 0—to_REPLACE & 2.339\\
2 & 59 & 1164.85 & 70.092 & 5.478 & 24.873\\
3 & 49 & 1180.28 & 70.888 & 21.438 & 96.127\\
\bottomrule
\end{tabular}
\end{table}

The 49-plate, three-pass design is the minimum within the verified family. A separate enumeration checked every equal-pass arrangement with nonempty passes for all odd plate counts from 3 to 49; only this design was feasible. Its cold-side hydraulic margin is only $3.873\,\mathrm{kPa}$. The 59-plate two-pass design provides substantially more pressure-drop margin, but neither nominal result establishes robustness to uncertain properties or correlations.

Seven automated checks passed: energy conservation, grid convergence, approximate agreement with the ideal counterflow effectiveness--NTU model, increasing duty with plate count, hydraulic summation for uneven pass groups, isothermal equilibrium, and continued search after a pressure failure. Agreement with effectiveness--NTU is checked within 3\%, rather than treated as exact, because the finite channel model includes end-channel effects. The original 13-plate design produces about $743.8\,\mathrm{kW}$ and a cold outlet of $48.37\,^{\circ}\mathrm{C}$.

\begin{figure}[ht]
\centering
\includegraphics[width=\linewidth]{figures/duty_vs_plates.png}
\caption{Duty and cold-side pressure drop versus odd plate count. Both thermal and hydraulic constraints must be enforced simultaneously.}
\end{figure}

\subsection{Sensitivity method and assumptions}
Local central differences, Morris screening, and first-order and total Sobol indices were calculated for the fixed 59-plate two-pass reference design. Ten independent uniform factors were varied. The plate gap (2--5 mm), hot inlet temperature (85--95 $^{\circ}$C), and hot flow ($\pm15\%$) follow the proposal's scenario ranges. Additional provisional ranges are: Nusselt multiplier 0.8--1.2; Reynolds exponent 0.60--0.70; each fouling resistance from zero to twice nominal; cold viscosity $\pm30\%$; conductivity 14--19 W/(m K); and friction multiplier 0.8--1.2. These are engineering scenarios, not fitted uncertainty distributions or validated literature bounds. Sensitivity rankings depend on these choices.

Morris screening used 32 trajectories and four levels. All factors were retained for Sobol analysis. Scrambled Sobol sampling used base sample sizes 256 and 512, requiring 3072 and 6144 model evaluations respectively. First-order and total-effect estimators used 1000 bootstrap resamples for 95\% confidence intervals, with seed 2026. Ten axial cells per channel were used for sensitivity runs; comparison with 80 cells at the baseline and eight sampled cases is reported separately. Raw input and output samples are retained for reproducibility. Pairwise second-order indices were not estimated.

\begin{table}[ht]
\centering
\caption{Preliminary cold-outlet Sobol indices at base sample size 512. Confidence columns are 95\% bootstrap half-widths.}
\begin{tabular}{lrrrr}
\toprule
Parameter & $S_1$ & Half-width & $S_T$ & Half-width\\
\midrule
TABLE_ROWS
\bottomrule
\end{tabular}
\end{table}

\begin{figure}[ht]
\centering
\includegraphics[width=\linewidth]{figures/sobol.png}
\caption{First-order and total-effect indices for cold outlet temperature, duty, and both pressure drops. Results use provisional scenario ranges and the constant-property model.}
\end{figure}

\subsection{Interpretation and remaining dependencies}
Duty and cold outlet temperature have identical sensitivity rankings because duty is an affine function of cold outlet temperature at fixed cold flow and heat capacity. Friction uncertainty affects pressure loss directly but does not change thermal performance in this model. Differences between total and first-order estimates must be assessed against their sampling intervals before inferring interactions.

The analysis must be repeated after the variable-property model and the literature-supported parameter table are delivered. Oil fraction, fitted viscosity parameters, chevron angle, and alternative Kumar/Martin correlations are not implemented in the supplied model. This analysis cannot determine whether constant properties are conservative, quantify a cleaning interval, or establish the reliability of the 49-plate alternative. The parameter ranges, sampling convergence comparison and numerical grid checks should accompany any presentation of the indices.

\paragraph{AI assistance.} Codex assisted with code review, search and hydraulic corrections, sensitivity scripts, verification execution and report drafting. The results require author review before submission.
'''
body=body.replace('0—to_REPLACE','0.469').replace('TABLE_ROWS','\n'.join(lines))
(root/'report_section.tex').write_text(body,encoding='utf-8')
comparison=[]
for output in ['T_c_out','Q','dP_h','dP_c']:
 a={r['parameter']:r for r in rows if r['N']=='256' and r['output']==output}
 b={r['parameter']:r for r in rows if r['N']=='512' and r['output']==output}
 comparison.append({'output':output,'max_change_S1':max(abs(float(a[k]['S1'])-float(b[k]['S1'])) for k in a),'max_change_ST':max(abs(float(a[k]['ST'])-float(b[k]['ST'])) for k in a)})
(root/'results/convergence.json').write_text(json.dumps(comparison,indent=2))
readme=root/'README.md'
readme.write_text(readme.read_text().split('\n## Executed sensitivity findings')[0])
with readme.open('a') as f:
 f.write('\n## Executed sensitivity findings\n\nCold outlet temperature leading total-effect indices at N=512:\n\n')
 for r in main[:5]:f.write(f"- {r['parameter']}: ST={float(r['ST']):.3f}, 95% bootstrap half-width {float(r['ST_conf']):.3f}; S1={float(r['S1']):.3f}.\n")
 f.write('\nSampling comparison (maximum absolute index change across factors):\n\n')
 for r in comparison:f.write(f"- {r['output']}: S1 {r['max_change_S1']:.3f}; ST {r['max_change_ST']:.3f}.\n")
 f.write('\nThese differences and the retained confidence intervals define the precision of this preliminary study; they do not establish convergence for every factor.\n')
print(json.dumps(comparison,indent=2));print([(r['parameter'],r['ST']) for r in main])
