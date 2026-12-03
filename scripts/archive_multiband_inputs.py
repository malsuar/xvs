"""Archive exact public input crops, without changing frozen pilot inputs."""
import hashlib
import json
from pathlib import Path
import numpy as np


def main():
    root=Path(__file__).resolve().parents[1]
    metadata=json.loads((root/'docs/multiband_inputs.json').read_text())
    arrays={}
    for name,expected in metadata['files'].items():
        raw=(root/'data/observing/multiband'/name).read_bytes()
        if hashlib.sha256(raw).hexdigest()!=expected:raise RuntimeError('input differs from frozen provenance')
        arrays[name]=np.frombuffer(raw,dtype=np.uint8)
    target=root/'data/observing/multiband_inputs.npz'
    np.savez_compressed(target,**arrays)
    report=dict(path=str(target.relative_to(root)),sha256=hashlib.sha256(target.read_bytes()).hexdigest(),
        csv_sha256=metadata['files'],bytes=target.stat().st_size,
        note='Exact third-party PHOENIX/ESO model crops. Source attribution/terms retained; not original observations or MIT software.')
    (root/'docs/multiband_archive.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2))


if __name__=='__main__':main()
