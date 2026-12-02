"""Generate the original and 1,000 block-bootstrap distance matrices."""
import argparse
from pathlib import Path
import numpy as np
p = argparse.ArgumentParser(description=__doc__)
p.add_argument('npz', type=Path)
p.add_argument('outdir', type=Path)
a = p.parse_args()
a.outdir.mkdir(parents=True, exist_ok=True)
with np.load(a.npz) as x:
    mismatch, called, ids = x['mismatch'], x['called'], x['sample_ids']
nblocks, nsamples, _ = mismatch.shape
rng = np.random.default_rng(20261015)
upper = np.triu_indices(nsamples,1)
def save_distance(m,c,name):
    if np.any(c[upper] == 0):
        raise ValueError(f'{name}: a sample pair has no jointly callable SNPs')
    d = np.divide(m,c,out=np.zeros_like(m),where=c>0)
    np.fill_diagonal(d,0)
    np.savetxt(a.outdir/name,d,fmt='%.10f')
save_distance(mismatch.sum(axis=0),called.sum(axis=0),'original.mdist')
for rep in range(1,1001):
    selected = rng.integers(0,nblocks,size=nblocks)
    weights = np.bincount(selected,minlength=nblocks)
    m = np.tensordot(weights,mismatch,axes=(0,0))
    c = np.tensordot(weights,called,axes=(0,0))
    save_distance(m,c,f'rep{rep:03d}.mdist')
(a.outdir/'sample_ids.txt').write_text('\n'.join(ids.tolist())+'\n',encoding='utf-8')
print('1000 bootstrap distance matrices saved.')
