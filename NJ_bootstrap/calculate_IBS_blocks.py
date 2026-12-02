"""Calculate pairwise IBS mismatch sums and callable SNP counts by 1-Mb block."""
import argparse
from pathlib import Path
import numpy as np
from bed_reader import open_bed

p = argparse.ArgumentParser(description=__doc__)
p.add_argument('prefix', type=Path, help='PLINK BED/BIM/FAM prefix (without extension)')
p.add_argument('outdir', type=Path)
a = p.parse_args()
a.outdir.mkdir(parents=True, exist_ok=True)
BLOCK = 1_000_000
blocks = {}
with open(str(a.prefix) + '.bim') as f:
    for idx, line in enumerate(f):
        x = line.split()
        blocks.setdefault((x[0], (int(x[3])-1)//BLOCK), []).append(idx)
with open(str(a.prefix) + '.fam') as f:
    ids = [line.split()[1] for line in f]
n = len(ids)
if n < 2 or len(set(ids)) != n or not blocks:
    raise ValueError('Require at least two unique sample IDs and nonempty SNP data')
mismatch_blocks, called_blocks, block_names = [], [], []
with open_bed(str(a.prefix) + '.bed') as bed:
    for k, ((chrom, block_id), indices) in enumerate(blocks.items(), 1):
        g = bed.read(index=(slice(None), np.array(indices)), dtype=np.float32)
        mismatch = np.zeros((n,n), dtype=np.float64)
        called = np.zeros((n,n), dtype=np.int64)
        for i in range(n):
            for j in range(i+1,n):
                valid = np.isfinite(g[i]) & np.isfinite(g[j])
                count = int(valid.sum())
                diff = np.abs(g[i,valid]-g[j,valid]).sum()/2 if count else 0.0
                mismatch[i,j] = mismatch[j,i] = diff
                called[i,j] = called[j,i] = count
        mismatch_blocks.append(mismatch)
        called_blocks.append(called)
        block_names.append(f'{chrom}:{block_id*BLOCK+1}-{(block_id+1)*BLOCK}')
        if k % 25 == 0 or k == len(blocks):
            print(f'{k}/{len(blocks)} blocks completed', flush=True)
m = np.sum(mismatch_blocks, axis=0)
c = np.sum(called_blocks, axis=0)
if np.any(c[np.triu_indices(n,1)] == 0):
    raise ValueError('At least one sample pair has no jointly callable SNPs')
d = np.divide(m,c,out=np.zeros_like(m),where=c>0)
np.fill_diagonal(d,0)
np.savez_compressed(a.outdir/'IBS_1Mb_blocks.npz', mismatch=np.array(mismatch_blocks), called=np.array(called_blocks), block_names=np.array(block_names), sample_ids=np.array(ids))
np.savetxt(a.outdir/'IBS_genomewide_flat_missing.mdist',d,fmt='%.10f')
print(f'{len(blocks)} blocks; {n} samples')
