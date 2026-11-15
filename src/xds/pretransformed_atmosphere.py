"""Commute the fixed linear observing map with atmospheric interpolation."""
from .local_spline_atmosphere import LocalSplineAtmosphere
from .observing_contamination import time_whiten


class PretransformedAtmosphere:
    """Same model/Jacobian as ObservedCOModel, without repeated dense products."""

    def __init__(self,axes,library,time,n_controls,transform,n_reference=12):
        self.model=LocalSplineAtmosphere(axes,library@transform,time,n_controls)
        self.time=self.model.time;self.n_parameters=self.model.n_parameters
        self.n_controls=n_controls;self.n_reference=n_reference

    def trajectory(self,coefficients):return self.model.trajectory(coefficients)

    def evaluate(self,coefficients,blocking):
        value,jac,moon=self.model.evaluate(coefficients,blocking)
        return tuple(time_whiten(a,self.n_reference) for a in [value,jac,moon])
