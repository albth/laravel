"""Choose one vessel-coupled and one typical human astrocyte for the animation.

vc      : soma surface within 1.5 um of a segmented lumen
typical : soma surface 12-25 um away, so its processes must reach the vessel

Both must sit well inside the slab (so the arbor is not clipped) and have a
c3 segment id so the full morphology can be meshed.
"""
import glob
import numpy as np, pandas as pd

EXT = np.array([4127_200, 2851_300, 174_800])    # nm
d = pd.concat([pd.read_csv(f) for f in glob.glob('pass1b_gaps*.csv')]).dropna(subset=['soma_id'])
d = d[d.gap_lumen_nm.notna()].copy()
d['soma_id'] = d.soma_id.astype(int)
d['L'] = d.gap_lumen_nm / 1000
d['vol'] = d.soma_vox * 0.256 * 0.256 * 2.112

som = pd.read_csv('somas.csv', na_values=['NULL'])
som['soma_id'] = som.soma_id.astype(int)
d = d.merge(som[['soma_id', 'c3_rep_strict', 'c3_rep_manual', 'layer']],
            on='soma_id', how='left', suffixes=('', '_s'))

a = d[(d.celltype == 'ASTROCYTE') & d.c3_rep_strict.notna()].copy()
print(f'{len(a)} astrocytes with a c3 segment in the measured set')

# keep cells comfortably inside the slab in x/y and mid-depth in z
m = 45_000
a = a[(a.xnm > m) & (a.xnm < EXT[0] - m) & (a.ynm > m) & (a.ynm < EXT[1] - m)
      & (a.znm > 55_000) & (a.znm < 125_000)]
# typical soma size, so neither exemplar is an outlier
lo, hi = a.vol.quantile(0.3), a.vol.quantile(0.8)
a = a[(a.vol >= lo) & (a.vol <= hi)]
print(f'{len(a)} after interior + typical-size filters '
      f'(soma {lo:.0f}-{hi:.0f} um3)')

vc = a[a.L < 1.5].sort_values('L')
ty = a[(a.L > 12) & (a.L < 25)].sort_values('vol', ascending=False)
print(f'\nvc candidates: {len(vc)}   typical candidates: {len(ty)}')
cols = ['soma_id', 'c3_rep_strict', 'layer', 'L', 'vol', 'xnm', 'ynm', 'znm']
print('\n-- vessel-coupled (closest first)')
print(vc[cols].head(8).to_string(index=False, float_format=lambda v: f'{v:.1f}'))
print('\n-- typical (largest soma first)')
print(ty[cols].head(8).to_string(index=False, float_format=lambda v: f'{v:.1f}'))

out = pd.concat([vc.head(8).assign(group='vc'), ty.head(8).assign(group='typical')])
out[cols + ['group']].to_csv('exemplar_candidates.csv', index=False)
print('\nwrote exemplar_candidates.csv')
