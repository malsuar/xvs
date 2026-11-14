"""Diagnostic figures for the conditional bright/low-g/large-companion pilot."""
import argparse
import csv
import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
from favorable_recovery import load_system
from xds.favorable_systems import SYSTEMS
from xds.molecular import load_co_lines,C
from xds.orbit_search import empirical_tail


LABELS=['Jupiter / Earth radius','Low g / 3 Earth radii','Low g / 4 Earth radii']
COLORS=['#3479a5','#b76536','#438348']
FAMILIES=['atmosphere','stellar','telluric','combined']


def read(path):
    with path.open() as f:return list(csv.DictReader(f))


def save(fig,root,name):
    for ext in ['png','pdf']:fig.savefig(root/f'outputs/{name}.{ext}',dpi=180)
    plt.close(fig)


def physics(root,tag):
    information=[]
    for system in SYSTEMS:information+=read(root/f'docs/favorable_{system.name}_information.csv')
    fig,axes=plt.subplots(2,2,figsize=(11,7.5),constrained_layout=True)
    ax=axes[0,0]
    for i,system in enumerate([SYSTEMS[0],SYSTEMS[1]]):
        ax.scatter(system.gravity,system.scale_height,s=65,color=COLORS[i])
        ax.annotate('Reference host' if i==0 else 'Both low-g hosts',(system.gravity,system.scale_height),
            xytext=(7,-15 if i==0 else -18),textcoords='offset points',fontsize=9,
            ha='left' if i==0 else 'left')
    ax.set(xlim=(0,20),ylim=(0,850),xlabel=r'Surface gravity [m s$^{-2}$]',ylabel='Reference scale height [km]',title='Recomputed hydrostatic columns, not signal scaling')
    ax=axes[0,1]
    for budget,color in [('8m_K6','#3479a5'),('8m_K3','#b76536')]:
        row=next(r for r in information if r['budget']==budget)
        x=0 if budget=='8m_K6' else 1
        ax.errorbar(x,float(row['sigma_median_ppm']),
            yerr=[[float(row['sigma_median_ppm'])-float(row['sigma_q16_ppm'])],
                  [float(row['sigma_q84_ppm'])-float(row['sigma_median_ppm'])]],fmt='o',color=color,capsize=4)
        ax.annotate(f"DIT {float(row['dit_seconds']):g} s\nLive {float(row['live_seconds']):g} s",(x,float(row['sigma_median_ppm'])),
            xytext=(0,22),textcoords='offset points',ha='center',fontsize=9)
    ax.set_xticks([0,1],['8 m, K=6','8 m, K=3'])
    ax.set(xlim=(-.5,1.5),ylim=(0,2450),ylabel='Uncertainty per resolution bin [ppm]',title='Five-minute cadence: linear detector + overheads')
    ax=axes[1,0]
    for j,(field,label,color,marker) in enumerate([('full_signal_norm','Full moon residual','#3479a5','o'),
        ('known_orbit_kinematic_norm','After atmospheric tangent removal','#b76536','s')]):
        values=[float(next(r for r in information if r['system']==s.name and r['budget']=='8m_K3')[field]) for s in SYSTEMS]
        ax.plot(np.arange(3),values,marker=marker,color=color,label=label)
    ax.axhline(5,color='0.5',ls=':',lw=1)
    ax.set_xticks(np.arange(3),['Reference','Low g, 3 Re','Low g, 4 Re'])
    ax.set(yscale='log',ylim=(.01,7),ylabel='Physical model separation / noise',title='K=3, favorable phase: norms are NOT significance')
    ax.set_yticks([.01,.1,1,5],['0.01','0.1','1','5'])
    ax.legend(fontsize=8)
    ax=axes[1,1]
    for system,color,label in zip(SYSTEMS,COLORS,['Earth radius','3 Re','4 Re']):
        d=system.diagnostics();ax.scatter(d['mass_ratio'],d['reflex_velocity_semiamplitude_km_s'],color=color,s=55,label=label)
        ax.annotate(f"{d['reflex_displacement_rp']:.3f} Rp",(d['mass_ratio'],d['reflex_velocity_semiamplitude_km_s']),
            xytext=(5,-14),textcoords='offset points',fontsize=8)
    ax.set(xscale='log',xlim=(.0015,.3),ylim=(-.08,1.7),xlabel='Companion / planet mass ratio',ylabel='Planetary reflex semi-amplitude [km/s]',
        title='Not negligible: rest-frame/centre track is conditional')
    ax.legend(fontsize=8,loc='upper left')
    save(fig,root,f'favorable_{tag}_physics')


def numerical(root,tag):
    fig,axes=plt.subplots(1,2,figsize=(11,4.5),constrained_layout=True)
    for i,(system,color) in enumerate(zip(SYSTEMS,COLORS)):
        report=json.loads((root/f'docs/favorable_{system.name}_validation.json').read_text())
        for j,(field,marker) in enumerate([('reference_error_noise_norm','o'),('moon_error_noise_norm','s')]):
            axes[0].scatter(i+(j-.5)*.14,max(r[field] for r in report['off_grid']),color=color,marker=marker,s=40)
        for j,marker in enumerate(['o','s','^']):
            axes[1].scatter(i+(j-1)*.15,100*report['refinements'][j]['moon_relative_difference'],marker=marker,color=color,s=40)
    for ax in axes:ax.set_xticks(np.arange(3),['Reference','Low g, 3 Re','Low g, 4 Re']);ax.set_yscale('log')
    axes[0].axhline(.1,color='0.5',ls=':');axes[1].axhline(2,color='0.5',ls=':')
    axes[0].set(ylabel='Maximum direct-map error / actual noise',title='Held-out physical states, three tests per system')
    axes[1].set(ylabel='Relative shadow difference [%]',title='Radial, combined and outer-domain refinements')
    axes[0].legend(handles=[Line2D([],[],ls='',marker=m,color='black',label=l) for m,l in [('o','Planetary reference'),('s','Moon residual')]],fontsize=8)
    axes[1].legend(handles=[Line2D([],[],ls='',marker=m,color='black',label=l) for m,l in [('o','Radial'),('s','Angular/radial/time'),('^','Outer domain')]],fontsize=8)
    save(fig,root,f'favorable_{tag}_numerics')


def recovery(root,tag):
    rates=read(root/f'docs/favorable_{tag}_rates.csv')
    fig,axes=plt.subplots(2,3,figsize=(13,7.5),constrained_layout=True)
    settings=[('8m_K6','atmosphere','#8a8a8a','x','K=6, atmospheric null'),
        ('8m_K6','robust','#3479a5','o','K=6, all nulls'),
        ('8m_K3','atmosphere','#b76536','x','K=3, atmospheric null'),
        ('8m_K3','robust','#438348','s','K=3, all nulls')]
    for column,(system,title) in enumerate(zip(SYSTEMS,LABELS)):
        for row,(stream,families) in enumerate([('validation',FAMILIES),('injection',['clean_fixed','combined_fixed','combined_random'])]):
            ax=axes[row,column]
            for j,(budget,method,color,marker,label) in enumerate(settings):
                selected=[next(r for r in rates if r['system']==system.name and r['budget']==budget and r['stream']==stream and r['family']==f and r['calibration']==method) for f in families]
                values=np.array([float(r['fraction']) for r in selected]);lo=np.array([float(r['ci95_low']) for r in selected]);hi=np.array([float(r['ci95_high']) for r in selected])
                ax.errorbar(np.arange(len(families))+(j-1.5)*.13,values,yerr=[values-lo,hi-values],fmt=marker,color=color,ms=4,capsize=2,label=label)
            labels=['Atm.','Stellar','Telluric','Both'] if row==0 else ['No added\ncontamination','Both\nfixed phase','Both\nrandom phase']
            ax.set_xticks(np.arange(len(families)),labels,fontsize=8)
            ax.axhline(.05,color='0.5',ls=':',lw=1)
            ax.set(ylim=(-.025,1.025),ylabel='False-candidate fraction' if row==0 else 'Injection candidate fraction',
                title=title if row==0 else 'Flags are not orbital recovery')
    handles,labels=axes[0,0].get_legend_handles_labels();fig.legend(handles,labels,loc='outside upper center',ncol=2,fontsize=8)
    save(fig,root,f'favorable_{tag}_recovery')
    calibration=read(root/f'docs/favorable_{tag}_calibration.csv')
    fig,axes=plt.subplots(1,3,figsize=(13,4.3),constrained_layout=True)
    for ax,system,title in zip(axes,SYSTEMS,LABELS):
        maximum=0.
        for family,color in zip(FAMILIES,['#3479a5','#82569d','#b76536','#438348']):
            values=np.array([float(r['statistic']) for r in calibration if r['system']==system.name and r['budget']=='8m_K3' and r['family']==family])
            grid=np.linspace(0,values.max()*1.1,300);maximum=max(maximum,float(np.sqrt(values.max())))
            ax.step(np.sqrt(grid),[empirical_tail(values,t) for t in grid],where='post',color=color,label=family)
        ax.axhline(.05,color='0.5',ls=':');ax.set(xlim=(0,maximum*1.06),yscale='log',ylim=(.01,1.1),
            xlabel='sqrt(maximum bounded score), not sigma',ylabel='Empirical tail probability',title=title+'; K=3')
    axes[0].legend(fontsize=8)
    save(fig,root,f'favorable_{tag}_null_tails')
    decisions=read(root/f'docs/favorable_{tag}_decisions.csv')
    fig,axes=plt.subplots(2,3,figsize=(12,7),constrained_layout=True)
    for column,(system,title) in enumerate(zip(SYSTEMS,LABELS)):
        for row,family in enumerate(['combined_fixed','combined_random']):
            ax=axes[row,column]
            for budget,color,marker in [('8m_K6','#3479a5','o'),('8m_K3','#438348','s')]:
                selected=[r for r in decisions if r['system']==system.name and r['budget']==budget and r['family']==family and r['stream']=='injection']
                faces=[color if r['flag_robust']=='True' else 'none' for r in selected]
                ax.scatter([float(r['period_ratio']) for r in selected],[float(r['phase_error']) for r in selected],
                    facecolors=faces,edgecolors=color,marker=marker,s=24,label=budget.replace('8m_',''))
            ax.axvline(1,color='0.5',ls=':');ax.set(xscale='log',xlim=(.3,4.2),ylim=(-.01,.51),
                xlabel='Maximum-score period / injected period',ylabel='Circular phase error [cycles]',
                title=title+(' / fixed phase' if row==0 else ' / random phase'))
            ax.set_xticks([.5,1,2,4],['0.5','1','2','4'])
    handles=[Line2D([],[],ls='',marker='o',color='#3479a5',label='K=6'),Line2D([],[],ls='',marker='s',color='#438348',label='K=3'),
        Line2D([],[],ls='',marker='o',color='black',label='All-null candidate flag'),Line2D([],[],ls='',marker='o',color='black',markerfacecolor='none',label='Not flagged')]
    fig.legend(handles=handles,loc='outside upper center',ncol=4,fontsize=8)
    save(fig,root,f'favorable_{tag}_orbits')


def maps(root,tag):
    lines=load_co_lines(root/'data/exomol/CO_Li2015',640.)
    rest=lines.wavenumber[np.argmax(lines.strength)]
    fig,axes=plt.subplots(1,3,figsize=(12,4.2),sharey=True,constrained_layout=True)
    for ax,system,title in zip(axes,SYSTEMS,LABELS):
        saved,shadow,model=load_system(root,system)
        signal=shadow.signal(np.zeros((2,len(model.time),3)),float(system.period(3)),system.phase_contact(),model.time,order=16)@saved['basis'].T
        velocity=C*np.log(saved['wavenumber']/rest);keep=abs(velocity)<25;data=signal[:,keep]*1e6
        maximum=np.max(abs(data));im=ax.imshow(data,origin='lower',aspect='auto',
            extent=[velocity[keep][0],velocity[keep][-1],-2,2],cmap='RdBu_r',vmin=-maximum,vmax=maximum)
        ax.set(xlabel='Model velocity [km/s]',title=title)
        fig.colorbar(im,ax=ax,label='Moon residual [ppm]',fraction=.046)
    axes[0].set_ylabel('Time [h]')
    fig.suptitle('Intrinsic EXOVEL at a predeclared contact phase; independent color scales',fontsize=11)
    save(fig,root,f'favorable_{tag}_maps')


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--tag',default='pilot');parser.add_argument('--physics-only',action='store_true')
    args=parser.parse_args();root=Path(__file__).resolve().parents[1]
    plt.rcParams.update({'font.size':10,'axes.titlesize':10,'legend.fontsize':8})
    physics(root,args.tag);numerical(root,args.tag);maps(root,args.tag)
    if not args.physics_only:recovery(root,args.tag)
