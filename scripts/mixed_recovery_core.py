"""Conditional mixed-atmosphere orbital score with recalibrated nulls."""
from dataclasses import replace
from pathlib import Path
import hashlib
import json

import numpy as np
from scipy.fft import rfft,irfft,next_fast_len
from scipy.interpolate import CubicSpline
from scipy.linalg import svd

from mixed_species_core import MixtureForward,MixtureState,BASE_ABUNDANCES
from ch4_opacity_core import ReferenceOpacity
from mixed_species_core import WaterOpacity
from screen_species_information import SYSTEM
from xds.favorable_systems import SystemShadow,SystemBank
from xds.observing_contamination import time_whiten
from xds.orbit_search import bounded_improvement


ANCHORS=[MixtureState(),
    MixtureState(temperature=646.,abundances=tuple(np.array(BASE_ABUNDANCES)*[.7,1.3,1.15]),wind=-.2,micro=.9,
                 wind_contrasts=(.1,-.1),width_contrasts=(.05,-.05)),
    MixtureState(temperature=686.,abundances=tuple(np.array(BASE_ABUNDANCES)*[1.3,.7,.85]),wind=.2,micro=1.1,
                 wind_contrasts=(-.1,.1),width_contrasts=(-.05,.05))]


class MomentGeometry:
    """Same integer-shift convolution, bounded to 16 moment modes at a time."""
    def __init__(self,saved):
        self.modes=saved['modes'];self.shifts=saved['shifts']
        self.left=np.zeros((192,len(self.modes)));self.left[:len(self.modes)]=np.eye(len(self.modes))
        self.geometry=dict(time=saved['time'])

    def evaluate(self,profiles,step):
        shifts=self.shifts/step
        if not np.allclose(shifts,np.rint(shifts)):raise ValueError('non-integer moment shifts')
        indices=np.rint(shifts-shifts[0]).astype(int);length=indices[-1]+1
        n=profiles.shape[-1];nf=next_fast_len(n+length-1);transformed=rfft(profiles,nf,axis=-1)
        start=int(round(-shifts[0]));rows=[]
        for i in range(0,len(self.modes),16):
            modes=self.modes[i:i+16];kernel=np.zeros((*modes.shape[:2],length));kernel[:,:,indices]=modes
            value=np.einsum('mrf,rf->mf',rfft(kernel,nf,axis=-1),transformed,optimize=True)
            rows.append(irfft(value,nf,axis=-1)[:,start:start+n])
        return np.concatenate(rows)


class OpacityEnvelope:
    def __init__(self,linear,log,eta):self.linear=linear;self.log=log;self.eta=eta
    def evaluate(self,*args,**kwargs):
        return (1-self.eta)*self.linear.evaluate(*args,**kwargs)+self.eta*self.log.evaluate(*args,**kwargs)


def make_forward(root,intervals,geometry,eta,moment=False):
    mode='log_inverse_T' if eta==1 else 'linear'
    model=MixtureForward(root,intervals,geometry,mode)
    if eta not in [0.,1.]:
        alternative={'CH4':ReferenceOpacity(root,'log_inverse_T'),'H2O':WaterOpacity(root,'log_inverse_T')}
        model.sources={k:OpacityEnvelope(v,alternative[k],eta) for k,v in model.sources.items()}
    if moment or eta not in [0.,1.]:
        h=hashlib.sha256(model.cache.name.encode()+Path(__file__).read_bytes())
        h.update(np.ascontiguousarray(geometry.left).tobytes());h.update(str(eta).encode())
        model.cache=root/'outputs/mixed_recovery_cache'/h.hexdigest()[:16];model.cache.mkdir(parents=True,exist_ok=True)
    return model


class OrbitGeometry(SystemShadow):
    """Reuse the validated SystemShadow exposure-integrated orbit weights."""
    def __init__(self,saved):
        self.system=SYSTEM;self.centers=saved['centers']
        self.position=[CubicSpline(self.centers,a,axis=0,extrapolate=False) for a in saved['left']]
        self.library=np.empty((saved['modes'].shape[0],0))


def row_basis(matrix,rtol=1e-12):
    matrix=np.asarray(matrix).reshape(-1,matrix.shape[-1])
    norms=np.linalg.norm(matrix,axis=1);active=norms>1e-30
    if not np.any(active):return np.zeros((0,matrix.shape[1]))
    _,s,v=svd(matrix[active]/norms[active,None],full_matrices=False,lapack_driver='gesdd')
    return v[s>s[0]*rtol]


def residual_basis(design,rtol=1e-8):
    norms=np.linalg.norm(design,axis=0);keep=norms>1e-30
    u,s,_=svd(design[:,keep]/norms[keep],full_matrices=False,lapack_driver='gesdd')
    return u[:,s>s[0]*rtol]


class PilotBank(SystemBank):
    """Fixed local null; full phase/period maximization and scalar amplitude fit."""
    def __init__(self,geometry,time,coefficient,rotation,null_basis,folder):
        self.shadow=geometry;self.time=time;self.order=16;self.n_reference=12
        self.limits=SYSTEM.period(SYSTEM.separation_limits())
        self.period_axis=np.geomspace(*self.limits,73);self.phase_axis=np.arange(1024)/1024
        p,ph=np.meshgrid(self.period_axis,self.phase_axis,indexing='ij')
        self.periods=p.ravel();self.phases=ph.ravel();self.n_templates=len(self.periods)
        self.dlog=np.log(self.period_axis[1]/self.period_axis[0]);self.dphase=1/1024
        self.coefficient=coefficient;self.rotation=rotation;self.null_basis=null_basis
        self.ur=np.einsum('tsj,sr->trj',time_whiten(null_basis.reshape(len(time),rotation.shape[0],-1),12),rotation)
        self.folder=folder;folder.mkdir(parents=True,exist_ok=True)
        self.parts=[]

    def point_values(self,period,phase):
        _,ti,_,w=self.shadow.orbit_weights([period],[phase%1],self.time,16)
        values=np.zeros((len(self.time),self.coefficient.shape[1]))
        np.add.at(values,ti,w@self.coefficient)
        return values

    def build(self):
        for start in range(0,self.n_templates,256):
            path=self.folder/f'batch_{start:06d}.npz'
            if not path.exists():
                oi,ti,_,w=self.shadow.orbit_weights(self.periods[start:start+256],self.phases[start:start+256],self.time,16)
                key=oi*len(self.time)+ti;unique,inverse=np.unique(key,return_inverse=True)
                values=np.zeros((len(unique),self.coefficient.shape[1]))
                np.add.at(values,inverse,w@self.coefficient)
                values=values.astype(np.float32);oi=unique//len(self.time);ti=unique%len(self.time)
                n=min(256,self.n_templates-start);projection=np.zeros((n,self.ur.shape[-1]))
                sums=np.zeros((n,values.shape[1]));norm=np.zeros(n)
                for t in np.unique(ti):
                    chosen=ti==t;v=values[chosen].astype(float);index=oi[chosen]
                    sums[index]+=v;norm[index]+=np.sum(v*v,axis=1)
                    projection[index]+=v@self.ur[t]
                norm-=np.sum(sums*sums,axis=1)/(12+len(self.time));norm-=np.sum(projection*projection,axis=1)
                if np.min(norm)<-1e-7:raise RuntimeError('negative projected orbital norm')
                np.savez_compressed(path,oi=oi,ti=ti,values=values,norm=np.maximum(norm,0))
            self.parts.append(path)
        print('BANK READY',self.folder.name,len(self.parts),flush=True)

    def conditional(self,null,noise):
        if noise!=1.:raise ValueError('count-whitened pilot requires unit noise')
        return dict(residual=time_whiten(null['residual'],12)@self.rotation,index=null.get('index'))

    def score_batch(self,residuals):
        observed=np.stack([time_whiten(r,12)@self.rotation for r in residuals],axis=-1)
        self.batch_scores=np.empty((len(residuals),self.n_templates))
        self.batch_amplitudes=np.empty_like(self.batch_scores)
        start=0
        for path in self.parts:
            with np.load(path) as a:
                correlation=np.zeros((len(a['norm']),len(residuals)))
                for t in np.unique(a['ti']):
                    chosen=a['ti']==t
                    correlation[a['oi'][chosen]]+=a['values'][chosen].astype(float)@observed[t]
                score,f=bounded_improvement(correlation,a['norm'][:,None])
                end=start+len(a['norm']);self.batch_scores[:,start:end]=score.T
                self.batch_amplitudes[:,start:end]=f.T;start=end
        print('BATCH SCORED',self.folder.name,len(residuals),flush=True)

    def score_grid(self,condition):
        if condition.get('index') is not None:
            i=condition['index'];return self.batch_scores[i],self.batch_amplitudes[i]
        scores=[];amplitudes=[]
        for path in self.parts:
            with np.load(path) as a:
                correlation=np.bincount(a['oi'],weights=np.einsum('ij,ij->i',a['values'],condition['residual'][a['ti']]),minlength=len(a['norm']))
                score,f=bounded_improvement(correlation,a['norm']);scores.append(score);amplitudes.append(f)
        return np.concatenate(scores),np.concatenate(amplitudes)

    def score_point(self,condition,period,phase):
        values=self.point_values(period,phase)
        projection=np.einsum('tr,trj->j',values,self.ur)
        norm=np.sum(time_whiten(values,12)**2)-projection@projection
        correlation=np.sum(values*condition['residual'])
        score,f=bounded_improvement(correlation,max(norm,0))
        return float(score),float(f)


def project_null(data,u):
    flat=data.ravel();return (flat-u@(u.T@flat)).reshape(data.shape)
