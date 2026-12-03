"""Reproducible multi-band figures and quantitative referee working report."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import NullLocator
import numpy as np
import scipy
from multiband_common import load_band, SYSTEM
from build_favorable_libraries import AXES
from xds.favorable_systems import SystemShadow
from xds.multiband import BANDS, COVERAGES, observing_templates, arm_budget
from xds.molecular import C, load_co_lines
from xds.orbit_search import empirical_tail
from xds.orbit_search import fit_null
from xds.observing_contamination import spectral_metric, time_whiten
from xds.pretransformed_atmosphere import PretransformedAtmosphere


COLORS=['#3479a5','#b76536','#438348']
LABELS={'K':'K','KM':'K+M','HKM':'H+K+M'}
FAMILIES=['atmosphere','stellar','telluric','combined']


def read(path):
    with path.open() as f:return list(csv.DictReader(f))


def save(fig,root,name):
    for ext in ['png','pdf']:fig.savefig(root/f'outputs/{name}.{ext}',dpi=180)
    plt.close(fig)


def physics(root,tag):
    rows=[];maps=[]
    fig,axes=plt.subplots(3,3,figsize=(12,8.5),constrained_layout=True)
    for i,(band,color) in enumerate(zip(BANDS,COLORS)):
        s=load_band(root,band.name);tpl=observing_templates(root,band,s['wavenumber'])
        counts,budget,keep=arm_budget(tpl)
        shadow=SystemShadow(AXES,s['shadow_library'],s['left'],s['centers'],s['rotation'],SYSTEM)
        moon=shadow.signal(np.zeros((2,48,3)),float(SYSTEM.period(3)),SYSTEM.phase_contact(),s['time'],order=16)@s['basis'].T
        row=dict(band=band.name,**budget,peak_absorption_residual_ppm=float(np.max(abs(moon))*1e6),
            retained_peak_absorption_residual_ppm=float(np.max(abs(moon[:,keep]))*1e6),
            wavelength_min_um=float(tpl['wavelength'].min()),wavelength_max_um=float(tpl['wavelength'].max()))
        _,transform=spectral_metric(s['basis'],counts['sigma'],keep,tpl['nuisance'])
        observed_model=PretransformedAtmosphere(AXES,s['library'],s['time'],5,transform)
        observed=time_whiten((moon@s['basis'])@transform,12)
        null=fit_null(observed_model,np.zeros_like(observed),1.)
        perpendicular=observed.ravel()-null['u']@(null['u'].T@observed.ravel())
        row['full_norm']=float(np.linalg.norm(observed))
        row['unprotected_norm']=float(np.linalg.norm(time_whiten(moon[:,keep]/counts['sigma'][keep],12)))
        row['independent_atmosphere_kinematic_norm']=float(np.linalg.norm(perpendicular))
        for k in ['source','sky','thermal','dark','read_variance']:
            row[k+'_median']=float(np.median(counts[k][keep]))
        rows.append(row)
        wave=tpl['wavelength'];index=np.argsort(wave)
        axes[0,i].plot(wave[index],np.max(abs(moon),axis=0)[index]*1e6,color=color,lw=.6)
        axes[0,i].set(title=band.description+' ('+band.name+')',xlabel=r'Wavelength [$\mu$m]',ylabel='Peak missing absorption [ppm]')
        axes[1,i].plot(wave[index],tpl['transmission'][index],color=color,lw=.6,label='Transmission')
        axes[1,i].axhline(.3,color='0.5',ls=':',lw=.8)
        axes[1,i].set(ylim=(-.03,1.03),xlabel=r'Wavelength [$\mu$m]',ylabel='Telluric transmission')
        ax=axes[2,i];ax.plot(wave[index],counts['sigma'][index]*1e6,color='0.75',lw=.6)
        usable=np.where(keep,counts['sigma']*1e6,np.nan)
        ax.plot(wave[index],usable[index],color=color,lw=.6)
        ax.set(yscale='log',ylim=(200,2e5),xlabel=r'Wavelength [$\mu$m]',ylabel='Noise / resolution bin [ppm]')
        ax.set_title(f"DIT {budget['dit_seconds']:g} s; {budget['retained_bins']}/{budget['total_bins']} bins",fontsize=10)
        lines=load_co_lines(root/'data/exomol/CO_Li2015',640.,band.lower,band.upper)
        rest=lines.wavenumber[np.argmax(lines.strength)];v=C*np.log(s['wavenumber']/rest);take=abs(v)<25
        maps.append((v[take],moon[:,take]*1e6,1e4/rest))
    save(fig,root,f'multiband_{tag}_spectra')
    from blind_co_recovery import write_csv
    write_csv(root/f'docs/multiband_{tag}_bands.csv',rows)
    fig,axes=plt.subplots(1,3,figsize=(12,3.8),sharey=True,constrained_layout=True)
    for ax,band,(v,data,rest) in zip(axes,BANDS,maps):
        maximum=float(np.max(abs(data)))
        im=ax.imshow(data,origin='lower',aspect='auto',extent=[v[0],v[-1],-2,2],cmap='RdBu_r',vmin=-maximum,vmax=maximum)
        ax.set(xlabel='Model velocity [km/s]',title=f'{band.name}: {rest:.5f} '+r'$\mu$m')
        fig.colorbar(im,ax=ax,label='Absorption residual [ppm]',fraction=.046)
    axes[0].set_ylabel('Time [h]');fig.suptitle('Same orbit; actual CO lines; independent color scales',fontsize=11)
    save(fig,root,f'multiband_{tag}_maps')
    info=[json.loads((root/f'outputs/multiband_runs/{tag}/{c}/information.json').read_text()) for c in COVERAGES]
    fig,axes=plt.subplots(1,3,figsize=(12,3.8),constrained_layout=True)
    for j,(field,label,color) in enumerate([('full_norm','Spectral protection only','#3479a5'),('kinematic_norm','+ atmospheric tangent removal','#b76536')]):
        axes[0].bar(np.arange(3)+(j-.5)*.3,[r[field] for r in info],width=.3,color=color,label=label)
    axes[0].set_xticks(range(3),['K','K+M','H+K+M'])
    axes[0].set(ylabel='Physical model separation / noise',title='Local norms, NOT discovery significance',ylim=(0,5.5))
    axes[0].axhline(5,color='0.5',ls=':',lw=1);axes[0].legend(fontsize=8)
    for i,(row,color) in enumerate(zip(rows,COLORS)):
        axes[1].bar(i,row['sigma_median_ppm'],color=color)
        axes[1].text(i,row['sigma_median_ppm']+40,f"{row['sigma_median_ppm']:.0f}",ha='center',fontsize=9)
    axes[1].set_xticks(range(3),[r['band'] for r in rows]);axes[1].set(ylabel='Median bin noise [ppm]',title='K=3, 8 m, independent detector arms',ylim=(0,1700))
    # Source Poisson variance is N; background/read terms enter twice.
    for j,(field,label,color) in enumerate([('source_median','Source','#3479a5'),('sky_median','2 x sky','#438348'),('thermal_median','2 x instrument thermal','#b76536'),('read_variance_median','2 x read','#82569d')]):
        factor=1 if field=='source_median' else 2
        axes[2].bar(np.arange(3)+(j-1.5)*.18,[factor*r[field] for r in rows],width=.18,color=color,label=label)
    axes[2].set_xticks(range(3),[r['band'] for r in rows]);axes[2].set(yscale='log',ylim=(1e-3,3e8),ylabel=r'Variance contribution [e$^2$ / bin]',title='Actual retained-bin budget')
    axes[2].legend(fontsize=7,loc='lower center',bbox_to_anchor=(.5,1.12),ncol=2,frameon=False)
    save(fig,root,f'multiband_{tag}_information')
    fig,axes=plt.subplots(1,2,figsize=(9,3.8),constrained_layout=True)
    for i,(band,color) in enumerate(zip(BANDS[1:],COLORS[1:])):
        r=json.loads((root/f'docs/multiband_{band.name}_validation.json').read_text())
        for j,(field,marker) in enumerate([('reference_error','o'),('moon_error','s')]):
            axes[0].scatter(i+(j-.5)*.12,max(c[field] for c in r['off_grid']),marker=marker,color=color)
            axes[1].scatter(i+(j-.5)*.12,r['combined_refinement'][field],marker=marker,color=color)
    for ax in axes:
        ax.set_xticks([0,1],['M','H']);ax.set_yscale('log');ax.axhline(.1,color='0.5',ls=':')
        ax.set_ylabel('Noise-weighted map difference')
    axes[0].set_title('Independent off-grid physical states');axes[1].set_title('Combined spatial / time refinement')
    axes[0].legend(handles=[Line2D([],[],ls='',marker='o',color='black',label='Planetary reference'),Line2D([],[],ls='',marker='s',color='black',label='Moon residual')],fontsize=8)
    save(fig,root,f'multiband_{tag}_numerics')
    return rows,info


def recovery(root,tag):
    rates=read(root/f'docs/multiband_{tag}_rates.csv');decisions=read(root/f'docs/multiband_{tag}_decisions.csv')
    fig,axes=plt.subplots(1,3,figsize=(12,4.1),constrained_layout=True)
    for j,(coverage,color) in enumerate(zip(COVERAGES,COLORS)):
        for ax,stream,families,method in [(axes[0],'validation',FAMILIES,'robust'),
            (axes[1],'injection',['clean_fixed','combined_fixed','combined_random'],'robust'),
            (axes[2],'injection',['clean_fixed','combined_fixed','combined_random'],'orbit')]:
            selected=[next(r for r in rates if r['coverage']==coverage and r['stream']==stream and r['family']==f and r['method']==method) for f in families]
            values=np.array([float(r['fraction']) for r in selected]);lo=np.array([float(r['ci95_low']) for r in selected]);hi=np.array([float(r['ci95_high']) for r in selected])
            ax.errorbar(np.arange(len(families))+(j-1)*.16,values,yerr=[values-lo,hi-values],fmt='os^'[j],color=color,capsize=3,label=LABELS[coverage])
    axes[0].set_xticks(range(4),['Atm.','Stellar','Telluric','Both'])
    for ax in axes[1:]:ax.set_xticks(range(3),['No added\ncontamination','Both\nfixed phase','Both\nrandom phase'])
    for ax in axes:ax.set_ylim(-.02,1.02);ax.set_ylabel('Fraction; exact 95% interval')
    axes[0].axhline(.05,color='0.5',ls=':');axes[0].set_title('Held-out false candidates')
    axes[1].set_title('Injection flags, not orbital recovery')
    axes[2].set_title('Flag + descriptive orbit match')
    handles,labels=axes[0].get_legend_handles_labels();fig.legend(handles,labels,loc='outside upper center',ncol=3)
    save(fig,root,f'multiband_{tag}_recovery')
    cal=read(root/f'docs/multiband_{tag}_calibration.csv')
    fig,axes=plt.subplots(1,3,figsize=(12,3.8),constrained_layout=True)
    for ax,coverage in zip(axes,COVERAGES):
        for family,color in zip(FAMILIES,['#3479a5','#82569d','#b76536','#438348']):
            v=np.array([float(r['statistic']) for r in cal if r['coverage']==coverage and r['family']==family])
            grid=np.linspace(0,max(v.max()*1.1,.01),300)
            ax.step(np.sqrt(grid),[empirical_tail(v,t) for t in grid],where='post',color=color,label=family)
        ax.axhline(.05,color='0.5',ls=':');ax.set(yscale='log',ylim=(.01,1.1),title=LABELS[coverage],
            xlabel='sqrt(maximum bounded score), not sigma',ylabel='Empirical tail probability')
    axes[0].legend(fontsize=8);save(fig,root,f'multiband_{tag}_null_tails')
    fig,axes=plt.subplots(2,3,figsize=(11,6.5),constrained_layout=True)
    for j,(coverage,color) in enumerate(zip(COVERAGES,COLORS)):
        for i,family in enumerate(['combined_fixed','combined_random']):
            selected=[r for r in decisions if r['coverage']==coverage and r['stream']=='injection' and r['family']==family]
            ax=axes[i,j]
            ax.axvspan(.9,1.1,color='0.93');ax.axhspan(0,.05,color='0.93')
            ax.scatter([float(r['period_ratio']) for r in selected],[float(r['phase_error']) for r in selected],s=24,
                facecolors=[color if r['flag_robust']=='True' else 'none' for r in selected],edgecolors=color)
            ax.set(xscale='log',ylim=(-.01,.51),xlabel='Estimated / injected period',ylabel='Circular phase error [cycles]',
                title=LABELS[coverage]+(' / fixed phase' if i==0 else ' / uniform phase'))
            ax.axvline(1,color='0.5',ls=':');ax.set_xticks([.5,1,2],['0.5','1','2'])
            ax.xaxis.set_minor_locator(NullLocator())
    fig.suptitle('Filled: candidate flag; gray bands: descriptive estimator tolerances, not confidence regions',fontsize=10)
    save(fig,root,f'multiband_{tag}_orbits')
    return rates


def report(root,tag,rows,info,rates):
    configs=json.loads((root/f'docs/multiband_{tag}_configs.json').read_text())
    trials=read(root/f'docs/multiband_{tag}_calibration.csv')+read(root/f'docs/multiband_{tag}_decisions.csv')
    if not all(np.isfinite(float(r['statistic'])) and float(r['statistic'])>=0 for r in trials):
        raise RuntimeError('invalid trial statistic; no trial may be discarded')
    checks=dict(searches=len(trials),paired_underlying_realizations=len(trials)//len(COVERAGES),
        refinements_without_reported_convergence=sum(int(r['refinement_failures']) for r in trials),
        total_refinement_seeds=3*len(trials),
        maximum_null_start_chi2_spread=max(float(r['null_start_spread']) for r in trials),
        null_spreads_above_0p001=sum(float(r['null_start_spread'])>1e-3 for r in trials),
        numpy_version=np.__version__,scipy_version=scipy.__version__)
    checks['uniform_phase_nonzero_template_support']={c:sum(float(r['signal_norm'])>0 for r in trials
        if r['coverage']==c and r['stream']=='injection' and r['family']=='combined_random') for c in COVERAGES}
    h_lines=load_co_lines(root/'data/exomol/CO_Li2015',640.,5555.,6667.)
    selected_h=(h_lines.wavenumber>=6000)&(h_lines.wavenumber<=6250)
    checks['H_window_line_strength_fraction_of_5555_6667_at_640K']=float(h_lines.strength[selected_h].sum()/h_lines.strength.sum())
    checks['strongest_H_CO_line_um_at_640K']=float(1e4/h_lines.wavenumber[np.argmax(h_lines.strength)])
    (root/f'docs/multiband_{tag}_checks.json').write_text(json.dumps(checks,indent=2)+'\n')
    def rate(coverage,stream,family,method='robust'):
        return next(r for r in rates if r['coverage']==coverage and r['stream']==stream and r['family']==family and r['method']==method)
    def counts(stream,family,method='robust'):
        return ', '.join(rate(c,stream,family,method)['flags']+'/'+rate(c,stream,family,method)['n'] for c in COVERAGES)
    text=['# CO multi-band extension: controlled recovery and false alarms','',
        '## Scope','',
        'We extended the favorable low-gravity, large-companion case to three disjoint CO vibrational bands. This is NOT a multi-species atmospheric retrieval: water and methane are not included. The synthetic solar host has K=3; the planet has Mp=0.25 Mj, Rp=1.4 Rj, T=640 K, veq=6 km/s and CO abundance 1e-4. The opaque companion has radius 4 Earth radii, density 1 g/cm3 and a=3 Rp. Its period is 47.66 h including companion mass. The same four-hour central window, five-minute exposure averages and known planetary rest frame/centre track are retained. These are not parameters inferred for Kepler-1625 b-i.','',
        'The combined conditions assume independent simultaneous H/K/M arms, each with 8% efficiency over disjoint wavelengths and its own linear detector schedule. This is a CONDITIONAL instrument design benchmark, not an available CRIRES+ mode or a certified ETC calculation. No spectral bin or photon is repeated. An actual single-arm instrument would need time sharing or additional transits; this experiment does not forecast either.','',
        'The inherited collision/Roche/Hill/rotational-breakup screens are instantaneous checks. They do not establish formation, age-dependent radius/chemistry, atmospheric retention or long-term tidal survival for this inflated planet and massive companion. Host, radius, mass and spin uncertainties are not searched here.','',
        '## Bands and count budget','',
        '| Band | Wavelength [um] | Usable / total bins | DIT [s] | Live / 300 s [s] | Median bin noise [ppm] | Intrinsic / retained peak [ppm] |',
        '| --- | ---: | ---: | ---: | ---: | ---: | ---: |']
    for r in rows:text.append(f"| {r['band']} | {r['wavelength_min_um']:.3f}--{r['wavelength_max_um']:.3f} | {r['retained_bins']}/{r['total_bins']} | {r['dit_seconds']:g} | {r['live_seconds']:.3f} | {r['sigma_median_ppm']:.1f} | {r['peak_absorption_residual_ppm']:.3f} / {r['retained_peak_absorption_residual_ppm']:.3f} |")
    text+=['',
        'The 12C16O fundamental (M), first overtone (K) and second overtone (H) are recalculated from ExoMol Li2015 transitions with temperature-dependent LTE strengths, H2 broadening, spherical hydrostatic columns, abundance saturation and local wind. PHOENIX and ESO SkyCalc are fetched over each padded interval; no K spectrum is extrapolated into H/M. The stellar continuum follows the inherited 5700 K Planck/Fnu slope normalized at Ks. This monochromatic normalization is not a full broadband photometric calibration.','',
        f"These are predeclared illustrative windows, not an optimization over each full photometric band. In particular, the H interval is only 1.600--1.667 um and excludes the strongest 640 K CO lines near {checks['strongest_H_CO_line_um_at_640K']:.5f} um. It contains {100*checks['H_window_line_strength_fraction_of_5555_6667_at_640K']:.2f}% of the integrated CO line strengths over 5555--6667 cm-1. This is a line-list diagnostic, not a transmission or information fraction. The small H increment therefore applies only to the selected interval; it must not be generalized to all of H. Extending or optimizing that window requires new spectra, counts and null calibration.",'',
        'R=100000 LSF and detector-bin integration are applied independently within each arm. Fixed masks retain telluric transmission >=0.3 and stellar normalized flux >=0.2. Six fixed spectral nuisance directions are removed per band; derivatives and shifts never cross spectral gaps. Detector linearity screens source+sky+thermal+dark charge, with a conservative peak/mean factor 2, before choosing a supported DIT. The budget includes sky subtraction, read/dark noise, a 280 K instrumental thermal surrogate, 2 s/read plus 30 s/nod overhead and one hour of shared out-of-transit reference. The exact I + 11^T/12 covariance is applied separately to each wavelength bin. These efficiencies, detector assumptions and residual amplitudes are not measured instrument/pipeline performance.','',
        '## Local information is not recovery','',
        '| Coverage | Retained bins | Before spectral protection | After spectral protection | Common atmosphere local norm | Independent per-band atmospheres | Ratio to K |',
        '| --- | ---: | ---: | ---: | ---: | ---: | ---: |']
    for r in info:
        independent=np.sqrt(sum(b['independent_atmosphere_kinematic_norm']**2 for b in rows if b['band'] in COVERAGES[r['coverage']]))
        unprotected=np.sqrt(sum(b['unprotected_norm']**2 for b in rows if b['band'] in COVERAGES[r['coverage']]))
        text.append(f"| {r['coverage']} | {r['retained_bins']} | {unprotected:.4f} | {r['full_norm']:.4f} | {r['kinematic_norm']:.4f} | {independent:.4f} | {r['kinematic_norm']/info[0]['kinematic_norm']:.4f} |")
    text+=['',
        'These are noise-weighted physical model separations at the predeclared contact phase, not discovery significance. The same bounded temperature, CO abundance and signed wind histories are shared across bands and fitted with five temporal controls per limb/quantity (30 parameters). The extra band ratios follow the same physical CO opacity rather than free copies of a lunar line. The modest M gain and almost negligible H increment are outcomes of line strengths, saturation, telluric/stellar masks, count noise and atmospheric degeneracy, not an imposed square-root line-count multiplier.','',
        'The stored full_norm is already AFTER projection of the fixed stellar/telluric spectral nuisance directions. It is full only relative to the subsequent atmospheric tangent projection. The separate before-protection column makes this distinction explicit; no unprotected recovery probability or unprotected false-alarm calibration is inferred from that local norm.','',
        'The independent-atmosphere column is a local sensitivity check only: it projects each band against its own 30 atmospheric controls before adding squared norms. Its smaller value quantifies the leverage supplied by assuming a common isothermal atmosphere across different line-forming heights. It is not a separately calibrated recovery experiment. Vertical temperature/wind gradients are absent from the joint model, so the common-atmosphere gain should not be treated as guaranteed in a real atmosphere.','',
        '## Independent calibration and recovery','',
        f"For each coverage we ran {configs['K']['n_calibration']} calibration nulls per atmosphere/stellar/telluric/combined family, {configs['K']['n_validation']} independent validation nulls per family, and {configs['K']['n_injections']} injections per clean-fixed/combined-fixed/combined-uniform-phase group. These are paired underlying realizations across coverage, NOT independent repeated planetary transits. All random phases remain in denominators. Planetary atmospheric, stellar and telluric temporal histories are shared across bands; their systematic errors do not average down as independent weather. Photon noise is independent between disjoint wavelength bins.",'',
        'Every data set is searched over 73 logarithmic periods x 1024 phases with three local refinements, physical P-a coupling and the same bounded efficient-score statistic. The orbit is not supplied to the search. Each coverage has its own calibration: p=(1+count[Tcal>=Tobs])/(1+Ncal), and the robust p is the maximum over the four null-family tails. Diagnostic alpha=0.05 and 64 calibration draws give minimum p=1/65, not zero. The test is calibrated for this finite search algorithm and represented nuisance distributions, not a globally optimized nonlinear likelihood ratio. No five-sigma claim or survey-wide/coverage-selection correction follows from these samples.','',
        '| Coverage | False flags: atmospheric | Stellar | Telluric | Combined |',
        '| --- | ---: | ---: | ---: | ---: |']
    for c in COVERAGES:
        rs=[rate(c,'validation',f) for f in FAMILIES]
        text.append('| '+c+' | '+' | '.join(r['flags']+'/'+r['n'] for r in rs)+' |')
    text+=['','| Coverage | Injection flags: no added stellar/telluric | Combined fixed phase | Combined uniform phase |','| --- | ---: | ---: | ---: |']
    for c in COVERAGES:
        rs=[rate(c,'injection',f) for f in ['clean_fixed','combined_fixed','combined_random']]
        text.append('| '+c+' | '+' | '.join(r['flags']+'/'+r['n'] for r in rs)+' |')
    text+=['','| Coverage | Flag + orbit match: clean fixed | Combined fixed | Combined uniform |','| --- | ---: | ---: | ---: |']
    for c in COVERAGES:
        rs=[rate(c,'injection',f,'orbit') for f in ['clean_fixed','combined_fixed','combined_random']]
        text.append('| '+c+' | '+' | '.join(r['flags']+'/'+r['n'] for r in rs)+' |')
    text+=['',
        'The separately predeclared orbit-match diagnostic requires a candidate flag, period error <=10% and circular phase error <=0.05 cycle. It is not a posterior confidence region or an extra selection of simulated systems. Candidate flags must not be reported as orbital recovery. Exact two-sided 95% binomial intervals are supplied in the rate table/figure; zero among 32 nulls still permits a false-candidate fraction up to 10.9%, and zero among 24 injections permits a candidate fraction up to 14.2%. Small differences in counts do not establish a statistically resolved gain in power. The new K Monte Carlo uses a new paired seed, so its realized counts need not equal the preceding favorable pilot.','',
        f"In K, K+M and H+K+M order, combined-contamination fixed-phase injections yield {counts('injection','combined_fixed')} candidate flags, versus {counts('validation','combined')} in independent combined nulls. Uniform-phase injections yield {counts('injection','combined_random')}; their denominators include phases with no atmospheric interception. The exact intervals are broad: the apparent fixed-phase gain is not by itself a robust demonstration of greater recovery power. The experiment without added stellar/telluric residuals yields {counts('injection','clean_fixed')}, so the extra contaminated flags must not be interpreted as intrinsic molecular sensitivity alone.",'',
        f"The flagged fixed-phase orbit-match counts are {counts('injection','combined_fixed','orbit')}; the uniform-phase counts are {counts('injection','combined_random','orbit')}. An isolated estimator match cannot establish orbital characterization. In particular, the tiny H contribution does not justify interpreting a change of one match as a new orbital constraint.",'',
        f"Nonzero uniform-phase template support is {checks['uniform_phase_nonzero_template_support']} (each denominator remains 24). This is only a geometric-support diagnostic, not an observational threshold or a selected recovery sample.",'',
        f"There are {checks['searches']} verified searches over {checks['paired_underlying_realizations']} paired underlying realizations. Of {checks['total_refinement_seeds']} local seeds, {checks['refinements_without_reported_convergence']} did not report convergence; best computed/grid fallback values are retained identically in calibration and testing. The largest nonlinear-null start spread is {checks['maximum_null_start_chi2_spread']:.4g} in chi2 ({checks['null_spreads_above_0p001']} cases above 1e-3). These diagnostics qualify the finite search algorithm and are not proof of a continuous global optimum.",'',
        '## Numerical checks','',
        'The old K observing inputs match exactly. The new H/M physical spectra pass off-grid uncompressed comparisons and 0.125 versus 0.25 km/s spectral sampling checks; combined 144 radial x 720 angular x 32 exposure-node calculations are compared with 72 x 480 x 16. New wavelength-dependent radial opacity weights are explicitly tested. All reported map-error norms are below 0.1 actual-noise units. Per-band spectra are assembled into a joint physical library with fixed 1e-12 squared-tail compression. Actual-library tests verify native versus joint shadows and full 74752-template scores. Pretransforming the fixed observing operator through the tensor spline is algebraically equivalent, including analytic Jacobians; it is not an approximation to the likelihood or an extra signal gain.','',
        '## Interpretation and remaining limits','',
        f"K+M increases the local kinematic norm by a factor {info[1]['kinematic_norm']/info[0]['kinematic_norm']:.3f}; adding H changes it by {100*(info[2]['kinematic_norm']/info[1]['kinematic_norm']-1):.3f}%. Thus the same number of extra spectral bins does not imply the same gain in distinguishable lunar information. Interpret the injection counts together with the independent null controls, not the strongest selected maximum.",'',
        'This remains a conditional CO-only atmospheric-component test. It omits other planetary absorbers, CIA/clouds, a chemical-equilibrium calculation, wavelength-dependent limb darkening/CLV beyond the inherited surrogate, and additional M-band planet/companion thermal spectra or eclipses. The non-negligible companion mass (Mm/Mp~0.146) produces planetary reflex motion and centre displacement; their uncertainties, the companion stellar transit/RM and its own atmosphere remain absent. They cannot be assumed harmless in a real target. Instrumental calibration errors and unknown shared-reference systematics outside the represented families are not calibrated here.','',
        'Atmospheric states are evaluated once per exposure, while moon motion and stellar weighting are quadrature-averaged over the five-minute interval. Individual detector-live intervals and continuous intra-exposure atmospheric variability are not separately integrated.','',
        'The inherited observing surrogate uses a fixed mid-window transmission/noise vector at zero systemic/barycentric velocity offset. Post-correction stellar/telluric residuals are added after instrumental binning; it is not a full high-resolution multiplication of star x telluric x planet followed by the LSF. Time-dependent telluric masking, barycentric/systemic velocity and a full raw-spectrum reduction can materially change M-band reach and need their own calibration. The modest M gain here must therefore not be interpreted as a universal limit on the fundamental CO band.','',
        'A further coverage experiment should include the stronger 1.56 um CO region before drawing a full-H conclusion. A scientifically distinct extension would include real H2O/CH4 opacity and independently constrained abundances, checking whether cross-species information breaks atmospheric degeneracy. Neither amounts to repeating a K template across more wavelengths, and no recovery gain is assumed in advance.','',
        '## Referee-response wording','',
        'We extended the controlled experiment from the 2.3 um CO overtone to disjoint H-, K- and M-band CO intervals. The spectra are recomputed from molecular transitions, rather than by scaling the original line count. The same atmospheric histories and orbital search are used jointly across bands; photon/sky/thermal/read noise, detector linearity and finite-reference covariance are retained per channel. Independent no-moon realizations recalibrate false alarms for every coverage. We report injection candidate fractions separately from period/phase estimator accuracy and local information. The combined cases are explicitly conditional on a simultaneous multi-arm design and should not be interpreted as an available CRIRES+ mode or a target-specific detection forecast.','',
        f"For the predeclared favorable phase, adding M raises the local atmospheric-orthogonal norm from {info[0]['kinematic_norm']:.2f} to {info[1]['kinematic_norm']:.2f}, while the selected 1.600--1.667 um H interval contributes negligibly for this CO-only atmosphere. This does not cover the stronger 1.56 um CO region or other molecular species. Under combined contamination, the fixed-phase candidate fractions are {counts('injection','combined_fixed')}, with broad sampling intervals and no established robust orbital recovery. The corresponding uniform-phase fractions are {counts('injection','combined_random')}. We therefore present these as controlled sensitivity tests, not evidence of a practical detection capability.",'',
        '## Reproduction and assets','',
        'See multiband_protocol.md, README commands, numerical validation JSON, input provenance and the frozen configurations. Exact third-party PHOENIX/ESO input crops are preserved in data/observing/multiband_inputs.npz and verified by multiband_archive.json; the fetch command restores these without depending on future service responses. The preceding population selection and favorable-pilot source/results remain unchanged. ExoMol-derived spectra remain CC BY-SA 4.0 with Li et al. (2015) attribution, separately from the software license. Large derived physical libraries and graphics are regenerated rather than committed as raw inputs.','',
        '- spectra.png/pdf: physical bands, telluric transmission and retained-bin noise.',
        '- maps.png/pdf: same orbit at an actual CO line in each band; independent color scales.',
        '- information.png/pdf: full versus kinematic local norms and detector budget.',
        '- numerics.png/pdf: direct-state and combined-refinement errors.',
        '- recovery.png/pdf: held-out false candidates, injection flags and orbit diagnostic.',
        '- null_tails.png/pdf: independent per-coverage calibration tails.',
        '- orbits.png/pdf: maximum-score period/phase errors, not posterior regions.','',
        'Figure filenames use outputs/multiband_'+tag+'_ as prefix.','',
        'Primary sources: [ExoMol CO Li2015](https://exomol.com/data/molecules/CO/12C-16O/Li2015/), [ESO SkyCalc](https://www.eso.org/observing/etc/doc/skycalc/helpskycalc.html), [CRIRES+ instrumental coverage](https://www.eso.org/sci/facilities/develop/instruments/crires_up.html).']
    (root/f'docs/multiband_{tag}_report.md').write_text('\n'.join(text)+'\n')
    files=list((root/'src/xds').glob('*.py'))+list((root/'scripts').glob('*multiband*.py'))
    manifest=dict(source_sha256={str(p.relative_to(root)):hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(files)},
        procedure_fingerprints={c:cfg['fingerprint'] for c,cfg in configs.items()},
        csv_sha256={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted((root/'docs').glob(f'multiband_{tag}_*.csv'))})
    (root/f'docs/multiband_{tag}_manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--tag',default='pilot');parser.add_argument('--physics-only',action='store_true')
    args=parser.parse_args();root=Path(__file__).resolve().parents[1]
    plt.rcParams.update({'font.size':10,'axes.titlesize':11,'legend.fontsize':8})
    rows,info=physics(root,args.tag)
    if not args.physics_only:report(root,args.tag,rows,info,recovery(root,args.tag))
