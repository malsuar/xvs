"""Vectorized unique-orbit accumulation, algebraically the same score bank."""
import numpy as np
from .favorable_systems import SystemBank
from .orbit_search import bounded_improvement


class FastSystemBank(SystemBank):
    def __init__(self,*args,**kwargs):
        super().__init__(*args,**kwargs)
        if any(len(np.unique(self.oi[idx]))!=len(idx) for _,_,idx in self.groups):
            raise ValueError('unique orbit/time/limb rows are required')

    def score_grid(self,condition):
        rank=condition['ur'].shape[-1]
        corr=np.zeros(self.n_templates);norm=np.zeros_like(corr)
        projections=np.zeros((self.n_templates,rank))
        sums=np.zeros((self.n_templates,self.shadow.library.shape[-1]))
        for g,t,idx in self.groups:
            if not len(idx):continue
            values=self.weights[idx]@condition['states'][g,t];oi=self.oi[idx]
            # oi is unique WITHIN each group; repeated times/limbs are handled
            # by successive updates, so generic repeated-index scatter is not needed.
            corr[oi]+=values@condition['residual'][t]
            norm[oi]+=np.sum(values*values,axis=1)
            projections[oi]+=values@condition['ur'][t]
            sums[oi]+=values
        norm-=np.sum(sums*sums,axis=1)/(self.n_reference+len(self.time))
        corr-=projections@condition['utr'];norm-=np.sum(projections*projections,axis=1)
        return bounded_improvement(corr,norm)
