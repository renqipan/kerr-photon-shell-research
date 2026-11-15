"""Lossless compression, without touching historical archives."""
from stage16_common import *


if __name__=='__main__':
    paths=sorted((OUT/'grid').glob('tubes_*.json'))
    if (OUT/'midpoint.json').exists():paths.append(OUT/'midpoint.json')
    for path in paths:
        raw=path.read_bytes();data=gzip.compress(raw,compresslevel=9,mtime=0)
        assert gzip.decompress(data)==raw
        path.with_suffix('.json.gz').write_bytes(data);path.unlink()
    total=packed=files=0
    for path in sorted((OUT/'grid').glob('tubes_*.json.gz'))+[OUT/'midpoint.json.gz']:
        data=path.read_bytes();raw=gzip.decompress(data);json.loads(raw)
        total+=len(raw);packed+=len(data);files+=1
    dump(OUT/'packing.json',dict(files=files,uncompressed_bytes=total,compressed_bytes=packed,lossless=True))
    print('losslessly packed',files,total,'->',packed,'bytes',flush=True)
