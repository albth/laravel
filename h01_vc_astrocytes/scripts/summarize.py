"""H01 result: is the vessel-coupled astrocyte a real population in human cortex?

Combines the full-volume gap sweep (pass1b) with the shape-preserving null
(pass2) and writes the summary table plus the main figure.
"""
import glob
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

INK, MUT = '#15181c', '#5c6572'
AST, OTH, NUL = '#2a78d6', '#9aa3ad', '#eb6834'
plt.rcParams.update({'font.size': 11, 'axes.edgecolor': '#b9c0c7',
                     'axes.labelcolor': INK, 'text.color': INK,
                     'xtick.color': MUT, 'ytick.color': MUT,
                     'axes.spines.top': False, 'axes.spines.right': False,
                     'figure.facecolor': 'white'})

obs = pd.concat([pd.read_csv(f) for f in sorted(glob.glob('pass1b_gaps*.csv'))])
obs = obs.dropna(subset=['soma_id'])
obs = obs[obs.gap_lumen_nm.notna()].copy()
obs['L'] = obs.gap_lumen_nm / 1000
obs['vol'] = obs.soma_vox * 0.256 * 0.256 * 2.112
print(f'observed: {len(obs)} somata over {obs.tile.nunique()} tiles')

nul = pd.concat([pd.read_csv(f) for f in sorted(glob.glob('pass2_null*.csv'))])
nul = nul.dropna(subset=['soma_id'])
print(f'null: {len(nul)} somata x {nul.n_valid.median():.0f} placements '
      f'over {nul.tile.nunique()} tiles')

THRESH = [(1, 'null_lt1'), (2, 'null_lt2'), (3, 'null_lt3')]
rows = []
for ct, gg in nul.groupby('celltype'):
    if len(gg) < 60:
        continue
    r = dict(celltype=ct, n=len(gg),
             soma_um3=round(obs[obs.celltype == ct].vol.median()))
    for t, col in THRESH:
        o = float((gg.obs_gap_nm < t * 1000).mean())
        e = float(gg[col].mean())
        # per-cell Bernoulli null -> variance of the expected count
        var = float((gg[col] * (1 - gg[col])).sum())
        z = (o * len(gg) - e * len(gg)) / max(np.sqrt(var), 1e-9)
        r[f'obs_{t}'] = round(100 * o, 2)
        r[f'exp_{t}'] = round(100 * e, 2)
        r[f'ratio_{t}'] = round(o / e, 2) if e > 0 else np.nan
        r[f'z_{t}'] = round(z, 1)
    rows.append(r)
tab = pd.DataFrame(rows).sort_values('ratio_2', ascending=False)
tab.to_csv('h01_enrichment.csv', index=False)
print('\nENRICHMENT vs shape-preserving null (observed % / chance %)')
print(tab.to_string(index=False))

# ---------------------------------------------------------------- figure
MAIN = ['ASTROCYTE', 'MG_OPC', 'OLIGO', 'PYRAMIDAL', 'INTERNEURON']
t = tab[tab.celltype.isin(MAIN)].set_index('celltype').reindex(
    [c for c in MAIN if c in set(tab.celltype)])
NICE = {'ASTROCYTE': 'astrocyte', 'MG_OPC': 'microglia / OPC',
        'OLIGO': 'oligodendrocyte', 'PYRAMIDAL': 'pyramidal',
        'INTERNEURON': 'interneuron'}

fig, ax = plt.subplots(1, 3, figsize=(15.6, 5.0))

# a: observed vs chance at 2 um
y = np.arange(len(t))[::-1]
ax[0].barh(y + .19, t.obs_2, height=.36, color=AST, label='observed')
ax[0].barh(y - .19, t.exp_2, height=.36, color=NUL, label='chance (shape-preserving null)')
for i, (yy, o, e) in enumerate(zip(y, t.obs_2, t.exp_2)):
    ax[0].text(max(o, e) + .5, yy, f'{o/e:.1f}x' if e > 0 else '-',
               va='center', fontsize=10.5, fontweight='bold', color=INK)
ax[0].set_yticks(y); ax[0].set_yticklabels([NICE[c] for c in t.index])
ax[0].set_xlabel('% of somata within 2 µm of a vessel lumen')
ax[0].set_title('a   Soma–vessel contact against chance', loc='left',
                fontweight='bold')
ax[0].legend(frameon=False, loc='lower right', fontsize=9.5)
ax[0].set_xlim(0, max(t.obs_2.max(), t.exp_2.max()) * 1.26)

# b: enrichment across thresholds
for c in t.index:
    ax[1].plot([1, 2, 3], [t.loc[c, f'ratio_{k}'] for k in (1, 2, 3)],
               'o-', lw=2, ms=6, color=AST if c == 'ASTROCYTE' else OTH,
               zorder=3 if c == 'ASTROCYTE' else 2,
               label=NICE[c] if c == 'ASTROCYTE' else None)
    ax[1].annotate(NICE[c], (3.04, t.loc[c, 'ratio_3']), fontsize=9.5,
                   va='center', color=AST if c == 'ASTROCYTE' else MUT)
ax[1].axhline(1, color=MUT, ls='--', lw=1)
ax[1].text(1.02, 1.03, 'no enrichment', fontsize=9, color=MUT)
ax[1].set_xticks([1, 2, 3]); ax[1].set_xlim(0.9, 4.4)
ax[1].set_xlabel('contact threshold (µm from lumen)')
ax[1].set_ylabel('observed ÷ chance')
ax[1].set_title('b   Enrichment is threshold-robust', loc='left', fontweight='bold')

# c: soma size vs contact -- the reason neurons are the wrong control
o2 = obs[obs.celltype.isin(MAIN)]
for c in MAIN:
    g = o2[o2.celltype == c]
    if not len(g):
        continue
    ax[2].scatter(g.vol.median(), 100 * (g.L < 2).mean(), s=120,
                  color=AST if c == 'ASTROCYTE' else OTH, zorder=3)
    ax[2].annotate(NICE[c], (g.vol.median(), 100 * (g.L < 2).mean()),
                   textcoords='offset points', xytext=(9, 4), fontsize=9.5,
                   color=AST if c == 'ASTROCYTE' else MUT)
ax[2].set_xscale('log')
ax[2].set_xlabel('median soma volume (µm³, log scale)')
ax[2].set_ylabel('% within 2 µm of lumen (raw)')
ax[2].set_title('c   Raw rates track soma size,\n     which is why the null matters',
                loc='left', fontweight='bold')

fig.suptitle('Vessel-coupled astrocytes in human cortex (H01)',
             x=0.006, y=0.995, ha='left', fontsize=15, fontweight='bold')
fig.text(0.006, 0.012,
         f'H01 temporal cortex, {len(obs):,} typed somata from the released cell-body '
         f'segmentation. Vessel = blood_vessels_segmented (lumen). Chance = each real '
         f'soma shape dropped at {int(nul.n_valid.median())} random valid positions in '
         f'its own tile (inside tissue, no vessel overlap).',
         fontsize=8.6, color=MUT)
fig.tight_layout(rect=[0, 0.035, 1, 0.96])
fig.savefig('h01_enrichment.png', dpi=150, bbox_inches='tight')
fig.savefig('h01_enrichment.pdf', bbox_inches='tight')
print('\nwrote h01_enrichment.png / .pdf / .csv')
