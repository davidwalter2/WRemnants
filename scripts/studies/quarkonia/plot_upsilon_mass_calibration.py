"""Plot the Kalman dimuon calibration and its independent checks across resonances."""
import argparse
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import mplhep as hep
import numpy as np
import hashlib
from scipy.linalg import block_diag
from wums import output_tools, plot_tools

from plot_upsilon_unfolding import REPO, source_diff
from calibrate_upsilon_mass_response import POLES

PT = [r"$13$–$20$", r"$20$–$32$", r"$\geq 32$"]
YS = [r"$0 \leq |Y| < 0.55$", r"$0.55 \leq |Y| < 1.25$", r"$1.25 \leq |Y| < 2.4$"]
COLORS = ['#206393','#c34a1d','#18846b']
STATES = [r'$\Upsilon(1\mathrm{S})$',r'$\Upsilon(2\mathrm{S})$',r'$\Upsilon(3\mathrm{S})$']


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('payload',type=Path)
    p.add_argument('outdir',type=Path)
    args = p.parse_args()
    args.outdir.mkdir(exist_ok=True,parents=True)
    record = json.loads(args.payload.read_text())
    v = np.asarray(record['parameters'])
    cov = np.asarray(record['covariance'])
    err = np.sqrt(np.diag(cov)).reshape(v.shape)
    errors = {name:np.sqrt(np.diag(np.asarray(c))).reshape(v.shape)
              for name,c in record['covariance_components'].items()}
    hep.style.use(hep.style.ROOT)
    meta = dict(payload_sha256=hashlib.sha256(args.payload.read_bytes()).hexdigest(), reference='Conditional fits in 4 MeV bins; widths are dimuon mass stretch factors.',
                git_diff=source_diff([Path(__file__), Path(__file__).with_name('calibrate_upsilon_mass_response.py')]))
    logargs = argparse.Namespace(payload=str(args.payload),outdir=str(args.outdir))
    def save(fig,name):
        plot_tools.save_pdf_and_png(str(args.outdir),name,fig)
        output_tools.write_logfile(str(args.outdir),name,args=logargs,wd=str(REPO),meta_info=meta)
        plt.close(fig)

    fig, axes = plt.subplots(2,1,figsize=(8.4,7),sharex=True,layout='constrained')
    for j,axis in enumerate(axes):
        y=v[:,:,j]*([1000,1][j])
        e=err[:,:,j]*([1000,1][j])
        axis.axhline([0,1][j],color='0.55',lw=1,ls='--')
        for i in range(3):
            axis.errorbar(np.arange(3)+(i-1)*.15,y[i],yerr=e[i],fmt=['o','s','D'][i],capsize=4,
                          color=COLORS[i],ms=6,label=YS[i])
        axis.tick_params(labelsize=13)
        axis.set_ylabel(['Mass shift [‰]', 'Width ratio'][j],fontsize=16)
    axes[0].legend(loc='best',fontsize=12,ncol=1)
    axes[0].set_title(r'MuOnia 2016 post-VFP    $\Upsilon(1\mathrm{S})$ calibration',fontsize=15,loc='left')
    axes[1].set_xticks(range(3),labels=PT)
    axes[1].set_xlim(-.45,2.45)
    axes[1].set_xlabel(r'Reconstructed dimuon $p_{\mathrm{T}}$ [GeV]',fontsize=15)
    save(fig,'kalman_mass_calibration')

    with (args.outdir/'kalman_mass_calibration.csv').open('w',newline='') as out:
        writer=csv.writer(out)
        writer.writerow(['abs_y_low','abs_y_high','pt_low_GeV','pt_high_GeV','fractional_shift','width_ratio',
                         'total_shift_error','total_width_error','stat_data_shift','stat_data_width',
                         'stat_mc_shift','stat_mc_width','model_shift','model_width'])
        for iy in range(3):
            for ip in range(3):
                writer.writerow([*record['abs_y_edges'][iy:iy+2],*record['pt_edges_GeV'][ip:ip+2],
                                 *v[iy,ip],*err[iy,ip],*errors['data_stat'][iy,ip],*errors['signal_mc_stat'][iy,ip],
                                 *errors['continuum_and_window'][iy,ip]])

    fig, axes=plt.subplots(2,3,figsize=(13.5,7.8),sharex=True,sharey='row',layout='constrained')
    H=np.tile(np.eye(2),(3,1))
    total_valid=np.zeros((2,2))
    free_valid=np.zeros(2)
    rows=[]
    validation_diffs = []
    validation_cov = []
    transfer = np.zeros((9,3,2))
    for desc in record['resonance_transfer_directions'].values():
        transfer[:,desc['state']-1,:] = np.array(desc['delta']).reshape(9,2)
    for idx,cell in enumerate(record['cells']):
        iy,ip=divmod(idx,3)
        held=cell['holdout']
        h1,h23=(held['refitted'][k] for k in ('core_1S','excited_2S_3S'))
        h=np.vstack([h1['parameters'],h23['parameters']])
        delta=h-v[iy,ip]
        vstat=block_diag(h1['data_stat_covariance'],h23['data_stat_covariance'])
        vmc=np.array(held['mc_jackknife_covariance'])
        validation_diffs.append(delta)
        validation_cov.append(vstat+vmc)
        residual_cov=vstat+vmc+H@cov[2*idx:2*idx+2,2*idx:2*idx+2]@H.T
        for i,state in enumerate(STATES):
            s = slice(2*i,2*i+2)
            residual_cov[s,s] += np.outer(transfer[idx,i],transfer[idx,i])
            for j,scale in enumerate([1000,1]):
                axes[j,iy].errorbar(ip+.17*(i-1),scale*delta[i,j],yerr=scale*np.sqrt(residual_cov[2*i+j,2*i+j]),
                                    fmt=['o','s','D'][i],color=COLORS[i],capsize=3,label=state if ip==0 else None)
            rows.append([iy,ip,i+1,*delta[i],np.sqrt(residual_cov[2*i,2*i]),np.sqrt(residual_cov[2*i+1,2*i+1])])
        for j,k in enumerate(('core_1S','excited_2S_3S')):
            for i,t in enumerate(('nominal','calibrated')):
                total_valid[j,i]+=held[t][k]['deviance']
            free_valid[j]+=held['refitted'][k]['deviance']
    for iy in range(3):
        for j in range(2):
            ax=axes[j,iy]
            ax.set_xlim(-.45,2.45)
            ax.axhline(0,color='.45',ls='--',lw=1,zorder=-3)
            ax.set_xticks(range(3),labels=PT)
            ax.tick_params(labelsize=12)
        axes[0,iy].set_title(YS[iy],fontsize=16)
        axes[1,iy].set_xlabel(r'$p_{\mathrm{T}}$ [GeV]',fontsize=15)
    axes[0,0].set_ylabel('Remaining mass shift [‰]',fontsize=15)
    axes[1,0].set_ylabel('Remaining width-ratio change',fontsize=15)
    handles,labels=axes[0,0].get_legend_handles_labels()
    fig.legend(handles,labels,loc='outside lower center',ncol=3,fontsize=14,frameon=False)
    fig.suptitle('Independent half of MuOnia data and simulation',fontsize=17)
    save(fig,'kalman_mass_holdout')
    with (args.outdir/'kalman_mass_holdout.csv').open('w',newline='') as out:
        writer=csv.writer(out)
        writer.writerow(['abs_y_index','pt_index','state','residual_fractional_shift','residual_width_ratio',
                         'combined_shift_error','combined_width_error'])
        writer.writerows(rows)
    print('Conditional holdout deviances 1S and 2S+3S, columns before, after, freely fitted')
    print(np.c_[total_valid,free_valid])
    diagnostics = {}
    for i in range(3):
        s = slice(2*i,2*i+2)
        d = np.array(validation_diffs)[:,i,:].ravel()
        common = cov + block_diag(*(c[s,s] for c in validation_cov))
        direction = transfer[:,i,:].ravel()
        total = common + np.outer(direction,direction)
        comparisons = {}
        for name, matrix in [('common_only', common), ('with_resonance_transfer', total)]:
            pulls = d / np.sqrt(np.diag(matrix))
            comparisons[name] = dict(wald_chi2=float(d@np.linalg.solve(matrix,d)), n_parameters=len(d),
                                     max_abs_marginal_pull=float(max(abs(pulls))),
                                     marginal_pulls=pulls.reshape(3,3,2).tolist())
        diagnostics[f'Y{i+1}S'] = comparisons
    summary = dict(heldout_events=record['inputs']['validation_events'], trained_events=record['inputs']['training_events'],
                   validation_note='The central values and transfer amplitudes are trained on the independent half. The choice to include transfer was motivated by the validation.',
                   peak_region_deviances={}, parameter_checks=diagnostics)
    for i, key in enumerate(('core_1S','excited_2S_3S')):
        summary['peak_region_deviances'][key] = {
            mode: dict(deviance=sum(c['holdout'][mode][key]['deviance'] for c in record['cells']),
                       ndof=sum(c['holdout'][mode][key]['ndof'] for c in record['cells']))
            for mode in ('nominal','calibrated','refitted')
        }
    (args.outdir/'kalman_mass_holdout.json').write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n')


if __name__ == '__main__':
    main()
