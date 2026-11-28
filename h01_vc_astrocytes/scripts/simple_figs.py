"""Two simplified figures: the H01 result, and H01 vs MICrONS.

Each figure carries one sentence. Everything that does not serve that
sentence is left out.
"""
import glob
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

INK, MUT = '#15181c', '#5c6572'
AST, OTH, NUL = '#2a78d6', '#9aa3ad', '#eb6834'
MOUSE, HUMAN = '#2a78d6', '#eb6834'
plt.rcParams.update({'font.size': 11.5, 'axes.edgecolor': '#b9c0c7',
                     'axes.labelcolor': INK, 'text.color': INK,
                     'xtick.color': MUT, 'ytick.color': MUT,
                     'axes.spines.top': False, 'axes.spines.right': False,
                     'figure.facecolor': 'white'})

obs = pd.concat([pd.read_csv(f) for f in sorted(glob.glob('pass1b_gaps*.csv'))])
obs = obs.dropna(subset=['soma_id'])
obs = obs[obs.gap_lumen_nm.notna()].copy()
obs['L'] = obs.gap_lumen_nm / 1000
nul = pd.concat([pd.read_csv(f) for f in sorted(glob.glob('pass2_null_w*.csv'))])
nul = nul.dropna(subset=['soma_id'])
ast = obs[obs.celltype == 'ASTROCYTE']
print(f'{len(obs)} somata measured, {len(ast)} astrocytes; null {len(nul)}')

NICE = {'ASTROCYTE': 'astrocyte', 'MG_OPC': 'microglia / OPC',
        'OLIGO': 'oligodendrocyte', 'PYRAMIDAL': 'pyramidal',
        'INTERNEURON': 'interneuron'}
ORDER = ['MG_OPC', 'OLIGO', 'ASTROCYTE', 'PYRAMIDAL', 'INTERNEURON']

rng = np.random.default_rng(0)
def enrich(ct, thr=1):
    g = nul[nul.celltype == ct]
    o = float((g.obs_gap_nm < thr * 1000).mean())
    e = float(g[f'null_lt{thr}'].mean())
    rs = []
    for _ in range(4000):
        i = rng.integers(0, len(g), len(g))
        oo = float((g.obs_gap_nm.values[i] < thr * 1000).mean())
        ee = float(g[f'null_lt{thr}'].values[i].mean())
        if ee > 0:
            rs.append(oo / ee)
    return dict(n=len(g), obs=100 * o, exp=100 * e, enr=o / e,
                lo=float(np.percentile(rs, 2.5)), hi=float(np.percentile(rs, 97.5)))
E = {c: enrich(c) for c in ORDER}

# =====================================================================  FIG 1
fig, ax = plt.subplots(1, 3, figsize=(16.4, 5.0))

# a -- the gap distribution: the phenotype is bimodal, not a continuum
bins = np.arange(0, 32.5, 1.0)
h, edges = np.histogram(ast.L, bins=bins)
cols = [NUL if e < 2 else '#c3c9d1' for e in edges[:-1]]
ax[0].bar(edges[:-1], h, width=1.0, align='edge', color=cols, edgecolor='white', lw=.4)
ax[0].axvline(2, color=INK, ls='--', lw=1.2)
pct = 100 * (ast.L < 2).mean()
ax[0].set_ylim(0, h.max() * 1.30)
ax[0].annotate(f'vessel-coupled:\n{pct:.1f}% of astrocytes',
               xy=(0.95, h[0] * 1.02), xytext=(4.2, h.max() * 1.16),
               fontsize=11, color=NUL, fontweight='bold', va='top',
               arrowprops=dict(arrowstyle='->', color=NUL, lw=1.6))
ax[0].annotate('almost nothing sits at 1-2 µm —\na cell body is touching, or it is not',
               xy=(1.7, h[1] + 8), xytext=(4.2, h.max() * 0.72),
               fontsize=10, color=INK, va='top',
               arrowprops=dict(arrowstyle='->', color=INK, lw=1.3))
ax[0].text(19.5, h.max() * 0.98, 'the rest reach the vessel\nonly with their processes',
           fontsize=10.5, color=MUT, va='top')
ax[0].set_xlabel('distance from astrocyte cell body to vessel lumen (µm)')
ax[0].set_ylabel('number of astrocytes')
ax[0].set_title('a   Cell bodies are either on a vessel or far from one',
                loc='left', fontweight='bold', fontsize=12.5)
ax[0].set_xlim(0, 32)

# b -- observed vs chance, by cell type
y = np.arange(len(ORDER))[::-1]
ax[1].barh(y + .19, [E[c]['obs'] for c in ORDER], .37,
           color=[AST if c == 'ASTROCYTE' else '#737d8a' for c in ORDER],
           label='observed')
ax[1].barh(y - .19, [E[c]['exp'] for c in ORDER], .37, color='#d8dde2',
           label='chance')
for i, c in enumerate(ORDER):
    ax[1].text(E[c]['obs'] + .5, y[i], f"{E[c]['enr']:.1f}×", va='center',
               fontsize=11.5, fontweight='bold',
               color=AST if c == 'ASTROCYTE' else INK)
ax[1].set_yticks(y); ax[1].set_yticklabels([NICE[c] for c in ORDER])
ax[1].set_xlabel('% of cell bodies within 1 µm of a vessel lumen')
ax[1].set_xlim(0, max(E[c]['obs'] for c in ORDER) * 1.22)
ax[1].legend(frameon=False, fontsize=10, loc='lower right')
ax[1].set_title('b   Every glial class beats chance; astrocytes by 4×',
                loc='left', fontweight='bold', fontsize=12.5)

# c -- by cortical layer
LAY = ['Layer 1', 'Layer 2', 'Layer 3', 'Layer 4', 'Layer 5', 'Layer 6', 'White matter']
sub = ast[ast.layer.isin(LAY)]
g = sub.groupby('layer').agg(n=('L', 'size'), pct=('L', lambda s: 100 * (s < 2).mean()))
g = g.reindex(LAY)
yy = np.arange(len(LAY))[::-1]
ax[2].barh(yy, g.pct, .62, color=AST)
for i, (p, n) in enumerate(zip(g.pct, g.n)):
    ax[2].text(p + .18, yy[i], f'{p:.1f}%  (n={int(n)})', va='center',
               fontsize=10, color=MUT)
ax[2].set_yticks(yy); ax[2].set_yticklabels(LAY)
ax[2].set_xlabel('% of astrocytes that are vessel-coupled')
ax[2].set_xlim(0, g.pct.max() * 1.55)
ax[2].set_title('c   Found in every layer, commonest in layer 5',
                loc='left', fontweight='bold', fontsize=12.5)

fig.suptitle('Vessel-coupled astrocytes in human cortex (H01)',
             x=0.006, y=0.995, ha='left', fontsize=16, fontweight='bold')
fig.text(0.006, 0.030,
         f'H01 human temporal cortex. {len(obs):,} typed cell bodies from the released '
         f'segmentation, {len(ast):,} of them astrocytes. Vessel = the released lumen '
         f'segmentation. "Vessel-coupled" = cell body surface within 2 µm of lumen, which is '
         f'about the vessel wall thickness.', fontsize=8.8, color=MUT)
fig.text(0.006, 0.008,
         f'Panel b uses a 1 µm threshold so it is directly comparable with the mouse data. '
         f'Chance = the same cell shape given 10-40 µm random displacements in its own tissue, '
         f'rejecting vessel overlap (n={E["ASTROCYTE"]["n"]} cells per class, 50 displacements each).',
         fontsize=8.8, color=MUT)
fig.tight_layout(rect=[0, 0.072, 1, 0.955])
fig.savefig('Fig1_h01_simple.png', dpi=150)
fig.savefig('Fig1_h01_simple.pdf')
print('wrote Fig1_h01_simple')

# =====================================================================  FIG 2
m = pd.read_csv('/home/user/laravel/microns_vc_astrocytes/results/'
                'gap_enrichment.csv').set_index('group')
fig, ax = plt.subplots(1, 2, figsize=(13.0, 5.6))

ma, ha = m.loc['astrocyte'], E['ASTROCYTE']
o = [100 * ma['obs1.0'], ha['obs']]
e = [100 * ma['exp1.0'], ha['exp']]
x = np.arange(2)
ax[0].bar(x - .19, o, .37, color=[MOUSE, HUMAN], label='observed')
ax[0].bar(x + .19, e, .37, color='#c3c9d1', label='chance')
for i, (enr, lo, hi) in enumerate([(ma['enr1.0'], ma['lo1.0'], ma['hi1.0']),
                                   (ha['enr'], ha['lo'], ha['hi'])]):
    ax[0].text(i, max(o[i], e[i]) + .3, f'{enr:.1f}× above chance\n({lo:.1f}–{hi:.1f})',
               ha='center', fontsize=11.5, fontweight='bold')
ax[0].set_xticks(x); ax[0].set_xticklabels(['mouse\n(MICrONS)', 'human\n(H01)'])
ax[0].set_ylabel('% of astrocyte cell bodies on a vessel')
ax[0].set_ylim(0, max(o) * 1.55)
ax[0].legend(frameon=False, fontsize=10, loc='upper right')
ax[0].set_title('a   The same share of astrocytes, in both species',
                loc='left', fontweight='bold', fontsize=12.5)

PAIRS = [('astrocyte', 'ASTROCYTE'), ('microglia', 'MG_OPC'),
         ('oligo', 'OLIGO'), ('23P', 'PYRAMIDAL'), ('BC', 'INTERNEURON')]
LBL = {'astrocyte': 'astrocyte', 'microglia': 'microglia / OPC',
       'oligo': 'oligodendrocyte', '23P': 'pyramidal', 'BC': 'interneuron'}
y = np.arange(len(PAIRS))[::-1]
for i, (mk, hk) in enumerate(PAIRS):
    mv = m.loc[mk, 'enr1.0']
    ax[1].plot([mv, E[hk]['enr']], [y[i] + .0, y[i] + .0], color='#cfd5dc', lw=2, zorder=1)
    ax[1].scatter(mv, y[i], s=95, color=MOUSE, zorder=3,
                  label='mouse (MICrONS)' if i == 0 else None)
    ax[1].scatter(E[hk]['enr'], y[i], s=95, color=HUMAN, marker='s', zorder=3,
                  label='human (H01)' if i == 0 else None)
ax[1].axvline(1, color=INK, ls='--', lw=1.2)
ax[1].text(1.06, -0.62, 'no enrichment', fontsize=9.5, color=MUT)
ax[1].set_xscale('log')
ax[1].set_xticks([0.2, 0.5, 1, 2, 5, 10, 20])
ax[1].set_xticklabels(['0.2', '0.5', '1', '2', '5', '10', '20'])
ax[1].set_yticks(y); ax[1].set_yticklabels([LBL[k] for k, _ in PAIRS])
ax[1].set_xlabel('how many times above chance (log scale)')
ax[1].legend(frameon=False, fontsize=10, loc='lower right')
ax[1].set_ylim(-0.95, len(PAIRS) - 0.35)
ax[1].set_title('b   Glia beat chance in both species',
                loc='left', fontweight='bold', fontsize=12.5)

fig.suptitle('Human vs mouse: the same phenotype, a less astrocyte-specific one',
             x=0.006, y=0.995, ha='left', fontsize=16, fontweight='bold')
fig.text(0.006, 0.090,
         'Mouse measures nucleus-to-lumen, human measures cell-body-to-lumen. The nucleus sits '
         'inside the cell body, so the\nmouse test is the stricter one and a like-for-like human '
         'number would be lower. Both use the same chance model.', fontsize=8.8, color=MUT)
fig.text(0.006, 0.012,
         'Caveat on b: neither chance model forbids landing on top of another cell body, only on '
         'a vessel. That inflates every\nclass, and more so in human, where there is far more '
         'neuropil per cell. Read the human neuron points as an upper bound.',
         fontsize=8.8, color=MUT)
fig.tight_layout(rect=[0, 0.155, 1, 0.95])
fig.savefig('Fig2_compare_simple.png', dpi=150)
fig.savefig('Fig2_compare_simple.pdf')
print('wrote Fig2_compare_simple')

print('\nnumbers used:')
for c in ORDER:
    print(f'  {NICE[c]:17s} obs {E[c]["obs"]:5.2f}%  chance {E[c]["exp"]:5.2f}%  '
          f'{E[c]["enr"]:5.2f}x ({E[c]["lo"]:.2f}-{E[c]["hi"]:.2f})')
print(f'  astrocyte vessel-coupled (<2um): {100*(ast.L<2).mean():.2f}% of {len(ast)}')
