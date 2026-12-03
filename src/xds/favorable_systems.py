"""Explicit synthetic systems for a conditional EXOVEL pilot, not real targets."""
from dataclasses import dataclass,asdict
import numpy as np
from scipy.optimize import minimize
from .detectability import GRAVITATIONAL_CONSTANT,JUPITER_MASS_KG,JUPITER_RADIUS_KM
from .dynamics import moon_period_hours,fluid_roche_limit_rp,stable_outer_moon_limit_rp
from .moving_shadow import MovingShadow
from .observing_contamination import ReferenceOrbitBank


EARTH_RADIUS_KM=6371.


@dataclass(frozen=True)
class PilotSystem:
    name: str
    planet_mass_mj: float
    planet_radius_rj: float
    moon_radius_re: float
    moon_density_g_cm3: float
    v_eq: float
    temperature: float=640.
    separation_rp: float=3.
    star_radius_solar: float=1.
    star_mass_solar: float=1.
    planet_period_days: float=30.

    @property
    def rp(self):return self.planet_radius_rj*JUPITER_RADIUS_KM
    @property
    def moon_radius(self):return self.moon_radius_re*EARTH_RADIUS_KM/self.rp
    @property
    def moon_mass_mj(self):
        return 4*np.pi/3*(self.moon_radius_re*EARTH_RADIUS_KM*1000)**3*self.moon_density_g_cm3*1000/JUPITER_MASS_KG
    @property
    def total_mass(self):return self.planet_mass_mj+self.moon_mass_mj
    @property
    def gravity(self):return GRAVITATIONAL_CONSTANT*self.planet_mass_mj*JUPITER_MASS_KG/(self.rp*1000)**2
    @property
    def density(self):return self.planet_mass_mj*JUPITER_MASS_KG/(4*np.pi/3*(self.rp*1000)**3)/1000
    @property
    def scale_height(self):return 1.380649e-23*self.temperature/(2.3*1.66053906660e-27*self.gravity)/1000
    @property
    def outer_thickness(self):return 24*self.scale_height*(self.temperature+80)/self.temperature/self.rp
    def period(self,a):return moon_period_hours(a,self.total_mass,self.planet_radius_rj)
    def separation(self,p):return self.separation_rp*(np.asarray(p)/self.period(self.separation_rp))**(2/3)
    def phase_contact(self):return float(1-np.arccos(-(1+5*self.scale_height/self.rp)/self.separation_rp)/(2*np.pi))

    @staticmethod
    def roche_lobe_fraction(q):
        return .49*q**(2/3)/(.6*q**(2/3)+np.log1p(q**(1/3)))

    def separation_limits(self):
        q=self.moon_mass_mj/self.planet_mass_mj
        lower=max(1+self.moon_radius,
            float(fluid_roche_limit_rp(self.density,self.moon_density_g_cm3)),
            (1+self.outer_thickness)/self.roche_lobe_fraction(1/q),
            self.moon_radius/self.roche_lobe_fraction(q))*1.02
        upper=float(stable_outer_moon_limit_rp(self.planet_period_days,self.total_mass,self.star_mass_solar,self.planet_radius_rj))
        return np.array([lower,upper])

    def diagnostics(self):
        lo,hi=self.separation_limits();a=self.separation_rp
        q=self.moon_mass_mj/self.planet_mass_mj;p=float(self.period(a))
        orbital_speed=2*np.pi*a*self.rp/(p*3600)
        vbreak=np.sqrt(GRAVITATIONAL_CONSTANT*self.planet_mass_mj*JUPITER_MASS_KG/(self.rp*1000))/1000
        valid=bool(lo<a<hi and self.v_eq<vbreak)
        return dict(**asdict(self),moon_radius_rp=self.moon_radius,moon_mass_mj=self.moon_mass_mj,
            mass_ratio=q,planet_density_g_cm3=self.density,gravity_m_s2=self.gravity,scale_height_km=self.scale_height,
            scale_height_over_rp=self.scale_height/self.rp,outer_thickness=self.outer_thickness,
            period_hours=p,phase_contact=self.phase_contact(),min_separation_rp=lo,max_separation_rp=hi,
            reflex_velocity_semiamplitude_km_s=orbital_speed*q/(1+q),
            reflex_displacement_rp=a*q/(1+q),rotation_gravity_ratio=(self.v_eq/vbreak)**2,
            instantaneous_screens_pass=valid)


SYSTEMS=[PilotSystem('bright_jupiter_earth',.7,1.1,1.,3.,12.),
    PilotSystem('lowg_subneptune',.25,1.4,3.,1.,6.),
    PilotSystem('lowg_neptune_radius',.25,1.4,4.,1.,6.)]


def stellar_moments_system(time,center,system):
    radius=695700*system.star_radius_solar/system.rp
    axis=((system.planet_period_days/365.25)**2*system.star_mass_solar)**(1/3)*149597870.7/system.rp
    x=np.asarray(center)+axis*np.sin(2*np.pi*np.asarray(time)/(24*system.planet_period_days))
    mu=np.sqrt(1-(x/radius)**2)
    if np.any(~np.isfinite(mu)) or np.any(mu<=0):raise ValueError('not fully stellar-backed')
    a0=.35;a1=.9;a2=-.25;mean=1-.4/3-.25/6
    common=(a1/mu+2*a2)/mean
    intensity=(a0+a1*mu+a2*mu*mu)/mean
    first=-common*x/radius**2
    second=-common/radius**2-a1*x*x/(mean*radius**4*mu**3)
    zsecond=-common/radius**2;m=system.moon_radius
    return np.stack([intensity,first*m,.5*second*m*m,.5*zsecond*m*m],axis=-1)


class SystemShadow(MovingShadow):
    def __init__(self,axes,library,left,centers,rotation,system):
        super().__init__(axes,library,left,centers,rotation,system.rp)
        self.system=system

    def orbit_weights(self,periods,phases,time,order=16):
        periods=np.atleast_1d(periods);phases=np.atleast_1d(phases)
        if len(periods)!=len(phases):raise ValueError('orbit arrays differ')
        nodes,weights=np.polynomial.legendre.leggauss(order)
        tq=np.asarray(time)[None,:,None]+nodes[None,None,:]*(5/120)
        center=-self.system.separation(periods)[:,None,None]*np.cos(2*np.pi*(tq/periods[:,None,None]+phases[:,None,None]))
        active=(abs(center)>self.centers[0])&(abs(center)<self.centers[-1])
        oi,ti,qi=np.where(active);uc=center[oi,ti,qi]
        branch=(uc>=0).astype(int);limb=1-branch;nm=self.library.shape[-2]
        totals=np.zeros((len(periods)*len(time)*2,nm))
        for b in [0,1]:
            selected=branch==b
            if not np.any(selected):continue
            coeff=self.position[b](abs(uc[selected]))
            star=stellar_moments_system(tq[0,ti[selected],qi[selected]],uc[selected],self.system)
            combined=np.einsum('nmk,nm->nk',coeff,star)*(weights[qi[selected]]/2)[:,None]
            row=(oi[selected]*len(time)+ti[selected])*2+limb[selected]
            np.add.at(totals,row,combined)
        rows=np.flatnonzero(np.linalg.norm(totals,axis=1)>1e-18)
        return rows//(2*len(time)),(rows//2)%len(time),rows%2,totals[rows]


class SystemBank(ReferenceOrbitBank):
    def __init__(self,shadow,time,n_periods=73,n_phases=1024,n_reference=12,geometry=None):
        self.shadow=shadow;self.time=time;self.order=16;self.n_reference=n_reference
        self.limits=shadow.system.period(shadow.system.separation_limits())
        if geometry is not None:
            for k in ['period_axis','phase_axis','periods','phases','n_templates','dlog','dphase','oi','ti','g','weights','groups']:
                setattr(self,k,getattr(geometry,k))
            return
        self.period_axis=np.geomspace(*self.limits,n_periods);self.phase_axis=np.arange(n_phases)/n_phases
        p,ph=np.meshgrid(self.period_axis,self.phase_axis,indexing='ij')
        self.periods=p.ravel();self.phases=ph.ravel();self.n_templates=len(self.periods)
        self.dlog=np.log(self.period_axis[1]/self.period_axis[0]);self.dphase=1/n_phases
        rows=[]
        for start in range(0,self.n_templates,256):
            oi,ti,g,w=shadow.orbit_weights(self.periods[start:start+256],self.phases[start:start+256],time,16)
            rows.append((oi+start,ti,g,w.astype(np.float32)))
        self.oi=np.concatenate([r[0] for r in rows]);self.ti=np.concatenate([r[1] for r in rows])
        self.g=np.concatenate([r[2] for r in rows]);self.weights=np.concatenate([r[3] for r in rows])
        self.groups=[(g,t,np.flatnonzero((self.g==g)&(self.ti==t))) for g in range(2) for t in range(len(time))]

    def search(self,null,noise,n_seeds=3,keep_grid=False):
        condition=self.conditional(null,noise);score,f=self.score_grid(condition)
        selected=[]
        for index in np.argsort(score)[::-1]:
            p=self.periods[index];ph=self.phases[index]
            if any(abs(np.log(p/self.periods[j]))<2*self.dlog and abs((ph-self.phases[j]+.5)%1-.5)<2*self.dphase for j in selected):continue
            selected.append(index)
            if len(selected)==n_seeds:break
        candidates=[];lo,hi=np.log(self.limits)
        for index in selected:
            lp=np.log(self.periods[index]);ph=self.phases[index]
            bounds=[(max(-1.5,(lo-lp)/self.dlog),min(1.5,(hi-lp)/self.dlog)),(-1.5,1.5)]
            def objective(z):return -self.score_point(condition,np.exp(lp+z[0]*self.dlog),ph+z[1]*self.dphase)[0]
            fit=minimize(objective,[0.,0.],method='L-BFGS-B',bounds=bounds,options=dict(maxiter=35,maxfun=150,ftol=1e-10,eps=1e-5))
            p=float(np.clip(np.exp(lp+fit.x[0]*self.dlog),self.limits[0],self.limits[1]));phase=float((ph+fit.x[1]*self.dphase)%1)
            value,fraction=self.score_point(condition,p,phase)
            if value<score[index]:p=float(self.periods[index]);phase=float(self.phases[index]);value=float(score[index]);fraction=float(f[index])
            candidates.append(dict(statistic=value,period=p,phase=phase,blocking=fraction,refinement_success=bool(fit.success)))
        result=dict(max(candidates,key=lambda c:c['statistic']),grid_max=float(score.max()),candidates=candidates)
        if keep_grid:result['grid']=score.reshape(len(self.period_axis),len(self.phase_axis))
        return result,condition
