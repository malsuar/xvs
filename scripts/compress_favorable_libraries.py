"""Physical operator compression with fixed tolerances, never trial outcomes."""
import hashlib
import json
from pathlib import Path
import numpy as np
from xds.favorable_systems import SYSTEMS


def eigenspace(gram):
    values,vectors=np.linalg.eigh(gram);order=np.argsort(values)[::-1]
    values=np.maximum(values[order],0);vectors=vectors[:,order]
    rank=int(np.searchsorted(np.cumsum(values),values.sum()*(1-1e-12))+1)
    return vectors[:,:rank],float(values[rank:].sum()/values.sum())


def main():
    root=Path(__file__).resolve().parents[1]
    for system in SYSTEMS:
        source=root/f'outputs/favorable_{system.name}.npz';raw=np.load(source)
        library=raw['shadow_library'];nm,ns=library.shape[-2:]
        gram=np.zeros((nm,nm))
        for node in library.reshape(-1,nm,ns):gram+=node@node.T
        spatial,tail_g=eigenspace(gram)
        reduced=np.einsum('mk,abcms->abcks',spatial,library)
        gram=np.zeros((ns,ns))
        for node in reduced.reshape(-1,reduced.shape[-2],ns):gram+=node.T@node
        spectral,tail_s=eigenspace(gram)
        compressed=reduced@spectral
        values={k:raw[k] for k in raw.files}
        values.update(shadow_library=compressed,left=raw['left']@spatial,rotation=raw['rotation']@spectral)
        target=root/f'outputs/favorable_{system.name}_fast.npz'
        np.savez_compressed(target,**values)
        report=dict(geometric_rank=spatial.shape[1],spectral_rank=spectral.shape[1],
            geometric_relative_squared_tail=tail_g,spectral_relative_squared_tail=tail_s,
            raw_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
            fast_sha256=hashlib.sha256(target.read_bytes()).hexdigest(),
            note='full molecular operator at all predeclared physical nodes; no observed/noisy trial is used')
        (root/f'docs/favorable_{system.name}_compression.json').write_text(json.dumps(report,indent=2)+'\n')
        print(system.name,report,flush=True)


if __name__=='__main__':main()
