"""Extract public HDF5 opacity subsets without downloading entire line lists."""
import argparse
from collections import OrderedDict
import hashlib
import io
import json
from pathlib import Path
import re
from urllib.parse import urlencode

import numpy as np


SHARE = 'https://keeper.mpdl.mpg.de/d/ccf25082fda448c8a0d0/'
PRT_PATH = ('/opacities/lines/line_by_line/CH4/12C-1H4/'
            '12C-1H4__Hargreaves.R1e6_0.3-28mu.xsec.petitRADTRANS.h5')
MM_URL = ('https://www.exomol.com/db/CH4/12C-1H4/MM/'
          '12C-1H4__MM.R15000_0.3-50mu.xsec.TauREx.h5')


class RangeFile(io.RawIOBase):
    """Bounded, validated HTTP range reads for h5py's standard file-like API."""
    def __init__(self, url, session=None, block=65536, limit=256*1024**2):
        super().__init__()
        self.url = url
        if session is None:
            import requests
            session = requests.Session()
        self.session = session
        self.block = block
        self.limit = limit
        self.position = 0
        self.total = None
        self.etag = None
        self.modified = None
        self.transferred = 0
        self.cache = OrderedDict()
        self.ranges = []
        self._get(0, 0)

    def _get(self, start, end):
        if self.transferred + end-start+1 > self.limit:
            raise RuntimeError('bounded opacity download budget exceeded')
        headers = {'Range': f'bytes={start}-{end}', 'Accept-Encoding': 'identity'}
        if self.etag:
            headers['If-Match'] = self.etag
        response = self.session.get(self.url, headers=headers, timeout=90, stream=True)
        try:
            response.raise_for_status()
            if response.status_code != 206:
                raise RuntimeError('server does not support partial download; refusing full file')
            match = re.fullmatch(r'bytes (\d+)-(\d+)/(\d+)', response.headers.get('Content-Range', ''))
            if not match or tuple(map(int, match.groups()[:2])) != (start, end):
                raise RuntimeError('incorrect HTTP range response')
            total = int(match[3])
            etag = response.headers.get('ETag')
            modified = response.headers.get('Last-Modified')
            if self.total is not None and (self.total != total or self.etag != etag or
                    (not etag and self.modified != modified)):
                raise RuntimeError('remote opacity changed during extraction')
            # Seafile's Last-Modified is the request time; its content ETag is stable.
            self.total, self.etag, self.modified = total, etag, modified
            self.url = response.url
            chunks = []
            received = 0
            for chunk in response.iter_content(chunk_size=65536):
                received += len(chunk)
                if received > end-start+1:
                    raise RuntimeError('response exceeds the requested range')
                chunks.append(chunk)
            raw = b''.join(chunks)
            if len(raw) != end-start+1:
                raise RuntimeError('truncated HTTP range')
            self.transferred += len(raw)
            self.ranges.append(dict(start=start, end=end, sha256=hashlib.sha256(raw).hexdigest()))
            return raw
        finally:
            response.close()

    def readable(self):
        return True

    def seekable(self):
        return True

    def tell(self):
        return self.position

    def seek(self, offset, whence=0):
        position = offset if whence == 0 else self.position+offset if whence == 1 else self.total+offset
        if position < 0:
            raise ValueError('negative seek')
        self.position = position
        return position

    def read(self, size=-1):
        size = self.total-self.position if size < 0 else min(size, self.total-self.position)
        if size < 0:
            return b''
        result = bytearray()
        while size:
            index, offset = divmod(self.position, self.block)
            if index not in self.cache:
                self.cache[index] = self._get(index*self.block, min((index+1)*self.block, self.total)-1)
                if len(self.cache) > 256:
                    self.cache.popitem(last=False)
            else:
                self.cache.move_to_end(index)
            count = min(size, len(self.cache[index])-offset)
            result.extend(self.cache[index][offset:offset+count])
            size -= count
            self.position += count
        return bytes(result)

    def readinto(self, buffer):
        raw = self.read(len(buffer))
        buffer[:len(raw)] = raw
        return len(raw)


def serial(value):
    if isinstance(value, bytes):
        return value.decode()
    if isinstance(value, np.ndarray):
        return [serial(v) for v in value.tolist()]
    if isinstance(value, np.generic):
        return serial(value.item())
    return value


def lower_bound(dataset, value):
    lo, hi = 0, len(dataset)
    while lo < hi:
        mid = (lo+hi)//2
        if dataset[mid] < value:
            lo = mid+1
        else:
            hi = mid
    return lo


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--source', choices=['prt', 'mm'], default='prt')
    parser.add_argument('--extract', action='store_true')
    args = parser.parse_args()
    import h5py
    root = Path(__file__).resolve().parents[1]
    destination = root/'data/screening/raw/ch4_hargreaves_k2148.npz'
    provenance = root/'docs/ch4_opacity_reference.json'
    if args.extract and args.source != 'prt':
        raise ValueError('low-resolution MM opacity is not a Doppler reference')
    expected = json.loads(provenance.read_text()) if provenance.exists() else None
    if args.extract and destination.exists():
        if expected is None or hashlib.sha256(destination.read_bytes()).hexdigest() != expected['crop_sha256']:
            raise RuntimeError('local reference crop differs from frozen provenance')
        print('Verified frozen public opacity crop', flush=True)
        return
    url = SHARE+'files/?'+urlencode(dict(p=PRT_PATH, dl=1)) if args.source == 'prt' else MM_URL
    with RangeFile(url, block=262144) as raw:
        if args.extract and expected is not None and (raw.etag,raw.total) != (expected['source_etag'],expected['source_bytes']):
            raise RuntimeError('upstream opacity changed; use an explicit new experiment, not this frozen snapshot')
        with h5py.File(raw, 'r') as h:
            description = {}
            for key, value in h.items():
                entry = dict(shape=value.shape, dtype=str(value.dtype), chunks=value.chunks,
                             attributes={k:serial(v) for k,v in value.attrs.items()})
                if value.size <= 500:
                    entry['values'] = serial(value[()])
                description[key] = entry
            print(json.dumps(dict(source=args.source, bytes_read=raw.transferred,
                                  total_bytes=raw.total, datasets=description), indent=2), flush=True)
            if args.extract:
                t = h['t'][:];p = h['p'][:]
                temperatures = [493., 666., 900.]
                ti = [int(np.flatnonzero(t == value)[0]) for value in temperatures]
                pi = np.flatnonzero(p <= .001)
                grid = h['bin_edges']
                lo, hi = lower_bound(grid, 3990.), lower_bound(grid, 5160.)
                nu = grid[lo:hi]
                sigma = np.empty((len(pi), len(ti), len(nu)))
                for i, ip in enumerate(pi):
                    for j, it in enumerate(ti):
                        sigma[i,j] = h['xsecarr'][int(ip),it,lo:hi]
                        print('CROP', float(p[ip]), float(t[it]), len(nu), raw.transferred, flush=True)
                if not np.all(np.isfinite(sigma)) or np.any(sigma < 0) or not np.all(np.diff(nu) > 0):
                    raise RuntimeError('invalid reference opacity')
                destination.parent.mkdir(parents=True, exist_ok=True)
                buffer = io.BytesIO()
                np.savez_compressed(buffer, wavenumber=nu, pressure=p[pi],
                                    temperature=t[ti], cross_section=sigma)
                encoded = buffer.getvalue()
                digest = hashlib.sha256(encoded).hexdigest()
                if expected is not None and digest != expected['crop_sha256']:
                    raise RuntimeError('new extraction differs from frozen crop; refusing to overwrite')
                destination.write_bytes(encoded)
                metadata = dict(source_url=url, documentation='https://petitradtrans.readthedocs.io/en/latest/content/available_opacities.html',
                    source='public petitRADTRANS Hargreaves/HITEMP opacity, not raw registered line files',
                    source_etag=raw.etag, source_bytes=raw.total, downloaded_bytes=raw.transferred,
                    source_schema=description, range_checksums=raw.ranges,
                    crop=str(destination.relative_to(root)),
                    crop_sha256=digest,
                    extraction=dict(wavenumber_request=[3990.,5160.], index_slice=[lo,hi],
                                    temperature=temperatures, pressure=p[pi].tolist()),
                    units='cm^2/molecule; primary isotopologue as supplied',
                    line_position_accuracy_validated=False, high_resolution_completeness_validated=False)
                if expected is None:
                    provenance.write_text(json.dumps(metadata, indent=2)+'\n')
                else:
                    print('Restored exact frozen crop; original provenance retained',flush=True)


if __name__ == '__main__':
    main()
