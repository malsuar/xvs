"""Exactly equivalent tensor splines using only their compact local support.

Unlike the old cardinal-node evaluation, each state reads 4^3 coefficients.
Only the moonless atmospheric channel is needed by the phase/period score.
"""
import numpy as np
from scipy.interpolate import make_interp_spline,BSpline
from .nonlinear_atmosphere import CoherentCOModel,temporal_basis


class LocalSplineAtmosphere(CoherentCOModel):
    def __init__(self,axes,library,time,n_controls):
        self.axes=axes;self.time=np.asarray(time);self.n_controls=n_controls
        self.temporal=temporal_basis(time,n_controls);self.n_parameters=6*n_controls
        coefficients=np.asarray(library[:,:,:,:,:,0,:])
        self.local_splines=[]
        for axis,nodes in enumerate(axes):
            spline=make_interp_spline(nodes,coefficients,k=3,axis=axis)
            coefficients=np.moveaxis(spline.c,0,axis)
            self.local_splines.append(BSpline(spline.t,np.eye(len(nodes)),3,extrapolate=False))
        self.coefficients=np.ascontiguousarray(coefficients.transpose(3,4,0,1,2,5))
        self.reference=self.evaluate(np.zeros(self.n_parameters),0.,subtract_reference=False)[0]

    def fields_at(self,p,derivatives=True):
        p=np.asarray(p)
        if np.any(abs(p)>1+1e-12):raise ValueError('atmosphere outside lookup bounds')
        fields=[];jac=[];nt=len(self.time);rows=np.arange(nt)
        for g in range(2):
            indices=[];weights=[];dw=[]
            for axis,spline in enumerate(self.local_splines):
                value=np.clip(p[g,:,axis],self.axes[axis][0],self.axes[axis][-1])
                interval=np.clip(np.searchsorted(spline.t,value,side='right')-1,3,len(self.axes[axis])-1)
                index=interval[:,None]-3+np.arange(4)
                indices.append(index);weights.append(spline(value)[rows[:,None],index])
                if derivatives:dw.append(spline(value,nu=1)[rows[:,None],index])
            selected=self.coefficients[g,rows[:,None,None,None],indices[0][:,:,None,None],
                indices[1][:,None,:,None],indices[2][:,None,None,:]]
            def evaluate(w):return np.einsum('ta,tb,tc,tabcs->ts',w[0],w[1],w[2],selected,optimize=True)
            value=evaluate(weights)
            fields.append(np.stack([value,np.zeros_like(value)],axis=1))
            derivative=[]
            if derivatives:
                for axis in range(3):
                    w=weights.copy();w[axis]=dw[axis]
                    d=evaluate(w);derivative.append(np.stack([d,np.zeros_like(d)],axis=1))
            jac.append(derivative)
        return np.array(fields),np.array(jac) if derivatives else None
