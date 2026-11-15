"""Paper-style diagnostics for the public CH4 opacity cross-check."""
import csv
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from scipy.ndimage import gaussian_filter1d

from ch4_opacity_core import ReferenceOpacity
from xds.molecular import C


def read_rows(root,name):
    with (root/'docs'/name).open() as stream:return list(csv.DictReader(stream))


def main():
    root=Path(__file__).resolve().parents[1]
    spectra=read_rows(root,'ch4_opacity_by_detector.csv')
    local=read_rows(root,'ch4_opacity_local_information.csv')
    common=read_rows(root,'ch4_opacity_common_controls.csv')
    controls=read_rows(root,'ch4_opacity_interpolation_controls.csv')
    audit=json.loads((root/'docs/ch4_opacity_numerical_audit.json').read_text())
    metadata=json.loads((root/'docs/ch4_opacity_reference.json').read_text())
    reference=ReferenceOpacity(root)
    previous=json.loads((root/'docs/species_screen_run_manifest.json').read_text())
    for name,digest in previous['files'].items():
        if hashlib.sha256((root/name).read_bytes()).hexdigest()!=digest:
            raise RuntimeError(f'frozen species screen changed: {name}')
    assert len(spectra)==108 and len(local)==6 and len(common)==6 and len(controls)==36
    assert audit['numerical_gate_passed']
    assert float(local[0]['depth_orthogonal_norm'])==float(read_rows(root,'species_screen_K2148_CH4_grid.csv')[0]['depth_orthogonal_norm'])
    for row in local:
        assert row['valid']=='True' and float(row['magnitude'])==4. and int(row['retained_bins'])==9189
    temperatures=[493.,666.,900.];orders=sorted({int(r['order']) for r in spectra},reverse=True)
    summary=[]
    for temperature in temperatures:
        for pressure in [1e-6,.001]:
            rows=[r for r in spectra if float(r['temperature'])==temperature and float(r['pressure'])==pressure]
            old=sum(float(r['hitran_integral']) for r in rows)
            new=sum(float(r['reference_integral']) for r in rows)
            summary.append(dict(temperature=temperature,pressure=pressure,reference_to_HITRAN=new/old,
                                net_opacity_deficit=1-old/new))
    plt.rcParams.update({'font.size':11,'axes.titlesize':13,'axes.labelsize':12,'pdf.fonttype':42,'savefig.dpi':190})
    colors=['#196f9b','#c67721','#55934c']
    def save(fig,name):
        for extension in ['png','pdf']:fig.savefig(root/f'outputs/{name}.{extension}',bbox_inches='tight')
        plt.close(fig)
    saved=np.load(root/'outputs/ch4_opacity_spectra.npz')
    fig,axes=plt.subplots(2,1,figsize=(10,7.1),constrained_layout=True)
    ax=axes[0]
    for i in range(18):
        nu=saved[f'nu_{i}'];step=C*np.median(np.diff(np.log(nu)))
        for key,label,color in [('hitran','HITRAN snapshot',colors[0]),('reference','Hot reference: Hargreaves / pRT',colors[1])]:
            curve=gaussian_filter1d(saved[f'{key}_{i}'],C/5000/np.sqrt(8*np.log(2))/step,mode='nearest')
            ax.plot(1e4/nu,curve,color=color,lw=1.1,label=label if i==0 else None,rasterized=True)
    ax.set_yscale('log');ax.set_xlabel(r'Vacuum wavelength [$\mu$m]')
    ax.set_ylim(1e-27,1e-20)
    ax.set_ylabel(r'Cross section [cm$^2$ molecule$^{-1}$]')
    ax.set_title('666 K, 1 microbar: display smoothed to R = 5000')
    ax.legend(fontsize=9,frameon=False)
    ax=axes[1]
    for k,temperature in enumerate(temperatures):
        values=[]
        for order in orders:
            rows=[r for r in spectra if float(r['temperature'])==temperature and float(r['pressure'])==1e-6 and int(r['order'])==order]
            values.append(sum(float(r['reference_integral']) for r in rows)/sum(float(r['hitran_integral']) for r in rows))
        ax.bar(np.arange(len(orders))+(k-1)*.25,values,.23,label=f'{temperature:.0f} K',color=colors[k])
    ax.set_xticks(range(len(orders)),orders);ax.set_xlabel('Echelle order (three detectors per order)')
    ax.set_ylabel('Integrated opacity: hot / HITRAN');ax.set_yscale('log')
    ax.axhline(1,color='0.4',lw=.8);ax.legend(frameon=False,ncol=3)
    ax.set_title('Actual K2148 intervals; detector/order gaps excluded')
    save(fig,'ch4_opacity_completeness')

    def select(rows,opacity,temperature,mode=None):
        found=[r for r in rows if r['opacity']==opacity and float(r['temperature'])==temperature
               and (mode is None or r['interpolation']==mode)]
        assert len(found)==1
        return found[0]
    fig,axes=plt.subplots(1,2,figsize=(11,4.5),constrained_layout=True)
    metrics=['protected_norm','kinematic_norm','depth_orthogonal_norm']
    for k,(opacity,mode,label) in enumerate([('HITRAN','line_strength','HITRAN'),('Hargreaves_pRT','linear','Hot reference')]):
        row=select(local,opacity,640.,mode)
        axes[0].bar(np.arange(3)+(k-.5)*.32,[float(row[m]) for m in metrics],.3,color=colors[k],label=label)
    axes[0].set_xticks(range(3),['Spectral\ncontrols','+ Atmosphere','+ Free depth'])
    axes[0].set_ylabel('Conditional noise-weighted signal norm')
    axes[0].set_title('640 K: update signal and atmospheric model')
    axes[0].legend(frameon=False)
    for k,(rows,opacity,mode,label) in enumerate([
        (local,'HITRAN','line_strength','HITRAN: own atmosphere'),
        (local,'Hargreaves_pRT','linear','Hot reference: own atmosphere'),
        (common,'Hargreaves_pRT','linear','Hot reference: old atmospheric controls')]):
        values=[float(select(rows,opacity,t,mode)['depth_orthogonal_norm']) for t in [640.,666.]]
        axes[1].bar(np.arange(2)+(k-1)*.25,values,.23,color=colors[k],label=label)
    axes[1].set_xticks(range(2),['640 K','666 K (native node)'])
    axes[1].set_ylabel('Norm after atmospheric and depth projection')
    axes[1].set_title('Sensitivity to the atmospheric control model')
    axes[1].set_ylim(0,3.)
    axes[1].legend(fontsize=8,frameon=False,loc='upper left')
    for ax in axes:ax.grid(axis='y',color='0.9');ax.set_axisbelow(True)
    save(fig,'ch4_opacity_information')

    fig,axes=plt.subplots(1,2,figsize=(11,4.4),constrained_layout=True)
    for k,mode in enumerate(['linear','log_inverse_T']):
        values=[]
        for order in orders:
            rows=[r for r in controls if r['mode']==mode and int(r['order'])==order]
            weights=[float(next(s['reference_integral'] for s in spectra if int(s['order'])==order and
                     int(s['detector'])==int(r['detector']) and float(s['temperature'])==666. and float(s['pressure'])==1e-6)) for r in rows]
            values.append(100*np.average([float(r['omitted_node_relative_l1']) for r in rows],weights=weights))
        axes[0].plot(orders,values,'o-',color=colors[k],label='Linear opacity / T' if k==0 else 'Log opacity / inverse T')
    axes[0].set_xticks(orders);axes[0].invert_xaxis();axes[0].set_xlabel('Echelle order')
    axes[0].set_ylabel('Held-out 666 K opacity error [% L1]')
    axes[0].set_title('Held-out temperature-node test')
    axes[0].legend(frameon=False,fontsize=9)
    # Show the largest opacity peak in the retained intervals, not an optimized signal window.
    i=max(range(18),key=lambda j:np.max(saved[f'reference_{j}']))
    nu=saved[f'nu_{i}'];peak=nu[np.argmax(saved[f'reference_{i}'])]
    keep=abs(C*np.log(nu/peak))<=8.;nu=nu[keep]
    axes[1].plot(C*np.log(nu/peak),reference.evaluate(nu,666.,1e-6),color='black',lw=1.8,label='Native 666 K')
    for k,mode in enumerate(['linear','log_inverse_T']):
        r=ReferenceOpacity(root,mode)
        axes[1].plot(C*np.log(nu/peak),r.evaluate(nu,666.,1e-6,omit=666.),color=colors[k],ls='--',label='Held out: '+mode.replace('_',' '))
    axes[1].set_xlabel('Log-wavenumber offset from opacity peak [km/s]')
    axes[1].set_ylabel(r'Cross section [cm$^2$ molecule$^{-1}$]')
    axes[1].set_title(f'Illustrative native profile at {1e4/peak:.6f} microns')
    axes[1].legend(frameon=False,fontsize=9)
    save(fig,'ch4_opacity_interpolation')

    lines=['# CH4 opacity completeness cross-check in K2148','',
        '## Outcome','',
        'The previous HITRAN-only CH4 screen is not opacity-complete against a public hot-list reference. '
        'At a native 666 K reference node the integrated opacity is 1.269 times larger, while the '
        'self-consistent local kinematic diagnostic is slightly smaller. This does not reverse '
        'the case for investigating CH4, but it rules out converting missing opacity into a '
        'proportional S/N gain. No new Monte Carlo or false-alarm calibration was performed.','',
        '## Public data and comparison design','',
        'The reference is the public petitRADTRANS R=1e6 Hargreaves CH4 opacity table, DOI '
        '10.3847/1538-4365/ab7a1a, generated by petitRADTRANS-v3.0.0a80 on 2023-10-13. '
        'It is supplied through the public Keeper share linked by the official pRT documentation. '
        'This is an openly supplied opacity product, not a downloaded registered HITEMP raw line list. '
        'No credentials or access restrictions were bypassed. The Hargreaves compilation includes '
        'high-temperature methane transitions and incorporates HITRAN2016; it is not fully independent '
        'of HITRAN, nor a replacement for experimental validation of every line position.','',
        f'Only {metadata["downloaded_bytes"]/1e6:.1f} MB were transferred from a {metadata["source_bytes"]/1e9:.2f} GB HDF5 file, '
        'using checked HTTP ranges and a stable source-content ETag. The crop covers 3990--5160 cm^-1, '
        '493/666/900 K and 1e-6/1e-5/1e-4/1e-3 bar. Its checksum, source schema and downloaded-range '
        'checksums are in `ch4_opacity_reference.json`. The full upstream file was not downloaded '
        'or assigned a new SHA256. Raw third-party inputs remain local and retain their own terms.','',
        'All comparisons retain the actual 18 K2148 detector intervals and gaps, the same synthetic '
        'planet/companion and phase, known planetary frame, K=4 count budget, R=80000 LSF, '
        '48 five-minute cadences, 162 s live integration per cadence and shared-reference noise '
        'of the preceding screen. No new population selection or optimized wavelength cut is introduced. '
        'The inherited annulus domain and geometric operator are held fixed.','',
        '## Opacity budget at matched native temperatures','',
        'Integrals are sums over actual detector intervals, not over their enclosing wavelength range. '
        'Both spectra include an additional 1 km/s Gaussian microturbulence before saturation. '
        'For the hot table this is a convolution on its log-wavenumber grid. The supplied thermal '
        'mass is 16 amu, compared with 16.0313 amu in the old CH4 calculation. Pressure-width '
        'and wing prescriptions are not identical; the low-pressure comparison and its pressure '
        'sensitivity control limit, but do not eliminate, these confounders.','',
        '| Temperature | Hot / HITRAN integral, 1 microbar | Net HITRAN deficit relative to reference |',
        '|---|---:|---:|']
    for row in summary:
        if row['pressure']==1e-6:
            lines.append(f'| {row["temperature"]:.0f} K | {row["reference_to_HITRAN"]:.3f} | {100*row["net_opacity_deficit"]:.1f}% |')
    lines += ['',
        'The 666 K ratios per detector range from 1.15 to 25.5; large ratios occur in weak '
        'intervals and must not be interpreted as the overall signal gain. The integrated deficit '
        'is a cross-source net opacity difference, not a literal fraction of missing transitions. '
        'HITRAN2024 and the supplied 2020 hot compilation are not nested catalogs. The hot table '
        'is used as supplied for its primary isotopologue; a possible terrestrial-abundance '
        'normalization convention is an additional ~1.2% scale ambiguity, smaller than the '
        '666 K discrepancy and degenerate with the fitted abundance.','',
        'Changing reference pressure from 1e-6 to 1e-5 bar gives at most 1.06e-5 relative L1 '
        'opacity change across the 18 intervals at 666 K after the adopted microturbulence. '
        'The 1 mbar integral ratios are nearly unchanged. Below the table minimum the adapter '
        'explicitly uses its lowest-pressure spectrum; temperature or wavelength extrapolation is forbidden.','',
        '## Effect on the EXOVEL diagnostic','',
        'The adapter changes only the opacity arrays injected into the frozen screen operator. '
        'Spherical hydrostatic columns, Beer-Lambert saturation, fractional blocking, rotational '
        'shifts, stellar/telluric weighting, LSF, binning and noise treatment remain unchanged. '
        'Atmospheric derivatives are recalculated for each opacity model: independent limb '
        'temperature, log abundance, wind and microturbulence, with five temporal controls '
        '(40 columns), plus free common line depth per exposure.','',
        '| Temperature | Catalog / interpolation | Protected norm | + Atmosphere | + Free depth |',
        '|---|---|---:|---:|---:|']
    for row in local:
        label='HITRAN' if row['opacity']=='HITRAN' else 'Hot / '+row['interpolation']
        lines.append(f'| {float(row["temperature"]):.0f} K | {label} | '+ ' | '.join(f'{float(row[m]):.3f}' for m in metrics)+' |')
    lines += ['',
        'At 640 K, the final norm decreases from 1.666 to 1.536--1.541 (about 7.5--7.8%), '
        'rather than increasing with integrated opacity. At the native 666 K point it decreases '
        'from 1.705 to 1.579--1.583. The two 666 K nominal spectra are identical; their small '
        'diagnostic difference comes from the off-node temperature derivatives, not interpolation '
        'of the nominal opacity. Retained peak deficits at 640 K are nearly unchanged '
        '(150.56 ppm versus 150.12--150.43 ppm), despite different residual information.','',
        'A separate common-control experiment freezes the old HITRAN atmospheric Jacobian '
        'and old depth template while changing the lunar spectrum. It gives 1.998 at 640 K '
        'and 2.091 at 666 K for the hot reference, instead of its self-consistent 1.536 and '
        '1.579. These larger values are not new detections: they demonstrate sensitivity to '
        'an inconsistent atmospheric control model. The protected spectral cosine between '
        'old and hot lunar templates is 0.941 at 640 K and 0.934 at 666 K. It is not a '
        'line-position calibration or an empirical recovery probability.','',
        'The norms are local, conditional information diagnostics, not calibrated detection '
        'significances. Increasing catalog opacity changes saturation, wavelength structure '
        'and atmospheric degeneracies; it cannot be represented by rescaling a Gaussian depth. '
        'This screen does not isolate which of these mechanisms accounts for every change.','',
        '## Temperature interpolation and numerical controls','',
        '640 K is not a native node. We compare linear interpolation of opacity in T with '
        'linear interpolation of log opacity in inverse T. Their final local norms agree '
        'within 0.33% at 640 K. Agreement between two interpolants is a sensitivity check, '
        'not a bound on the error of the unavailable true 640 K hot spectrum.','',
        'A deliberately wider held-out-node test reconstructs 666 K using only 493 and '
        '900 K. Relative L1 opacity errors across detectors span 6.3--38.8% for linear '
        'opacity interpolation and 8.7--13.0% for log opacity/inverse-T interpolation. '
        'Those errors do not directly bound the shorter 493--666 K interpolation near '
        '640 K, but show why the coarse table alone cannot certify temperature derivatives '
        'or fine-temperature retrievals. The existing HITRAN interpolants and hot spectra '
        'must not be assumed to have identical thermal responses.','',
        'The independent numerical adapter audit passes the preceding tolerances: halving '
        'fine velocity sampling (0.25 to 0.125 km/s) changes the reference by 0.0109 noise '
        'units and the moon signal by 0.00262; three to five pressure nodes gives '
        '2.67e-5 and 2.12e-6. Halving local derivative steps changes the final projected '
        'norm by 4.33e-5 relatively. These controls concern the implemented interpolant, '
        'not the completeness or accuracy of the underlying spectroscopy.','',
        '## Interpretation and next step','',
        'The public high-resolution reference is sufficient to reject opacity completeness '
        'of the previous standard-catalog CH4 screen and quantify its impact in this system. '
        'It does not certify absolute completeness or laboratory-level line positions, and '
        'the limited temperature grid remains a retrieval-model uncertainty.','',
        'The next controlled experiment should use the hot-opacity reference consistently '
        'for signal and atmospheric controls, with independently uncertain CH4/H2O/CO '
        'abundances rather than summed single-species norms. A native-node test can avoid '
        'nominal temperature interpolation; any experiment retaining 640 K must carry '
        'interpolation/model uncertainty explicitly. More Monte Carlo on the frozen '
        'HITRAN-only model would reduce simulation noise without addressing this bias. '
        'No additional full 50-billion-transition download is required to establish this '
        'conclusion. A target-specific forecast would still require validated line positions '
        'and the previously identified instrumental and orbital uncertainties.','',
        '## Figures','',
        '![Opacity budget and temperature dependence](../outputs/ch4_opacity_completeness.png)','',
        '![Self-consistent versus frozen atmospheric controls](../outputs/ch4_opacity_information.png)','',
        '![Held-out temperature interpolation check](../outputs/ch4_opacity_interpolation.png)','',
        '## Primary sources','',
        '- [pRT opacity availability and high-resolution CH4 source](https://petitradtrans.readthedocs.io/en/latest/content/available_opacities.html).',
        '- [Public pRT input-data share](https://keeper.mpdl.mpg.de/d/ccf25082fda448c8a0d0/).',
        '- [Hargreaves et al. 2020, CH4 for HITEMP](https://arxiv.org/abs/2001.05037).',
        '- [ExoMol MM dataset and alternate opacity products](https://www.exomol.com/data/molecules/CH4/12C-1H4/MM/).',
        '- [ExoMolOP methods and resolution limits](https://doi.org/10.1051/0004-6361/202038350).','']
    (root/'docs/ch4_opacity_validation_report.md').write_text('\n'.join(lines))
    files=[root/'scripts'/name for name in ['fetch_ch4_opacity_reference.py','ch4_opacity_core.py',
           'validate_ch4_opacity.py','audit_ch4_opacity_forward.py','report_ch4_opacity_validation.py',
           'screen_species_information.py','species_screen_core.py']]
    files+=sorted((root/'src/xds').glob('*.py'))
    files+=sorted(p for p in (root/'docs').glob('ch4_opacity_*') if p.suffix in ['.csv','.json'] and p.name!='ch4_opacity_run_manifest.json')
    files += [root/'docs/species_screen_run_manifest.json',root/'outputs/multiband_cache/validation/geometry.npz']
    manifest=dict(new_Monte_Carlo_trials=0,new_false_alarm_trials=0,matched_native_temperatures=temperatures,
        numerical_gate_passed=True,absolute_completeness_passed=False,line_positions_validated=False,
        opacity_summary=summary,files={str(p.relative_to(root)):hashlib.sha256(p.read_bytes()).hexdigest() for p in files})
    (root/'docs/ch4_opacity_run_manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    print('Opacity report and three PNG/PDF figures written; no new Monte Carlo.',flush=True)


if __name__=='__main__':main()
