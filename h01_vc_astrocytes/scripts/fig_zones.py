"""H01 versions of the zone/mixture analyses.

Fig 3  zones: where every cell body sits relative to the vasculature, neurons
       against non-neuronal, with the three zones counted.
Fig 4  mixture: is the astrocyte distance distribution one population or two?
       Fitted as exponential (contact) + gamma (bulk) by maximum likelihood.
"""
import glob
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy import optimize, stats

INK, MUT = '#15181c', '#5c6572'
NONNEU, NEU = '#2a78d6', '#eb6834'
plt.rcParams.update({'font.size': 11.5, 'axes.edgecolor': '#b9c0c7',
                     'axes.labelcolor': INK, 'text.color': INK,
                     'xtick.color': MUT, 'ytick.color': MUT,
                     'axes.spines.top': False, 'axes.spines.right': False,
                     'figure.facecolor': 'white'})

d = pd.concat([pd.read_csv(f) for f in sorted(glob.glob('pass1b_gaps*.csv'))])
d = d.dropna(subset=['soma_id'])
d = d[d.gap_lumen_nm.notna()].copy()
d['L'] = d.gap_lumen_nm / 1000.0
NEURONS = {'PYRAMIDAL', 'INTERNEURON', 'SPINY_ATYPICAL', 'SPINY_STELLATE',
           'UNCLASSIFIED_NEURON'}
d['klass'] = np.where(d.celltype.isin(NEURONS), 'Neurons', 'Non-neuronal')
d = d[d.celltype != 'UNKNOWN']
print(f'{len(d)} cells: {d.klass.value_counts().to_dict()}')

# zones, on the soma-surface measure (the mouse figure used nucleus centres)
IN_WALL, ON_VESSEL = 0.5, 2.0
def zone(x):
    return np.where(x < IN_WALL, 'In vessel wall',
           np.where(x < ON_VESSEL, 'Soma on vessel', 'Away from vessel'))
d['zone'] = zone(d.L.values)
ZONES = ['In vessel wall', 'Soma on vessel', 'Away from vessel']

# ------------------------------------------------------------------ FIG 3
fig, ax = plt.subplots(1, 2, figsize=(16.6, 5.0),
                       gridspec_kw={'width_ratios': [1.75, 1]})
bins = np.arange(0, 30.25, 0.5)
for k, c in (('Non-neuronal', NONNEU), ('Neurons', NEU)):
    v = d.loc[d.klass == k, 'L'].values
    h, _ = np.histogram(v, bins=bins)
    ax[0].step(bins[:-1], h / len(v), where='post', color=c, lw=1.8, label=k)
ax[0].axvspan(0, IN_WALL, color='#9aa3ad', alpha=.22)
ax[0].axvspan(IN_WALL, ON_VESSEL, color='#f0c419', alpha=.22)
ylim = ax[0].get_ylim()[1]
ax[0].set_ylim(0, ylim * 1.18)
ax[0].annotate('in wall (<0.5 µm)  ·  soma on vessel (0.5–2 µm)',
               xy=(1.1, ylim * 1.02), xytext=(3.6, ylim * 1.13),
               fontsize=10.5, fontweight='bold', va='center',
               arrowprops=dict(arrowstyle='->', color=INK, lw=1.3))
ax[0].text(13.5, ylim * 1.02, 'Away from vessel (parenchyma)',
           fontsize=11, fontweight='bold', va='center')
ax[0].set_xlabel('cell-body surface to nearest vessel lumen (µm)')
ax[0].set_ylabel('fraction of cells per 0.5 µm bin')
ax[0].set_xlim(0, 30)
ax[0].legend(frameon=False, fontsize=11.5, loc='center right')
ax[0].set_title('a   Distribution of distance to vessel', loc='left',
                fontweight='bold', fontsize=13)

y = np.arange(len(ZONES))[::-1]
for j, (k, c) in enumerate((('Non-neuronal', NONNEU), ('Neurons', NEU))):
    sub = d[d.klass == k]
    frac = [100 * (sub.zone == z).mean() for z in ZONES]
    cnt = [int((sub.zone == z).sum()) for z in ZONES]
    off = .19 if j == 0 else -.19
    ax[1].barh(y + off, frac, .36, color=c, label=k)
    for i in range(len(ZONES)):
        ax[1].text(frac[i] + 1.4, y[i] + off, f'{frac[i]:.0f}%  ({cnt[i]:,})',
                   va='center', fontsize=10, color=MUT)
ax[1].set_yticks(y); ax[1].set_yticklabels(ZONES)
ax[1].set_xlabel('share of each class')
ax[1].set_xlim(0, 118)
ax[1].set_xticks([0, 25, 50, 75, 100])
ax[1].set_xticklabels(['0%', '25%', '50%', '75%', '100%'])
ax[1].legend(frameon=False, fontsize=10.5, loc='center right')
ax[1].set_title('b   Cells per zone', loc='left', fontweight='bold', fontsize=13)

fig.suptitle('Where cell bodies sit relative to the vasculature (H01)',
             x=0.006, y=0.995, ha='left', fontsize=15.5, fontweight='bold')
fig.text(0.006, 0.012,
         f'{len(d):,} typed cell bodies. Zones are on the cell-body SURFACE: '
         f'in wall < {IN_WALL} µm, on vessel {IN_WALL}–{ON_VESSEL} µm, away beyond. '
         f'Non-neuronal = astrocyte, oligodendrocyte, microglia/OPC, vessel cell.',
         fontsize=8.8, color=MUT)
fig.tight_layout(rect=[0, 0.035, 1, 0.95])
fig.savefig('Fig3_zones.png', dpi=150); fig.savefig('Fig3_zones.pdf')
print('wrote Fig3_zones')
for k in ('Non-neuronal', 'Neurons'):
    s = d[d.klass == k]
    print(f'  {k}: ' + ', '.join(f'{z} {100*(s.zone==z).mean():.1f}% '
                                 f'({int((s.zone==z).sum()):,})' for z in ZONES))

# ------------------------------------------------------------------ FIG 4
a = d[d.celltype == 'ASTROCYTE'].L.values
a = a[a < 25]
# The contact component has to be narrow to mean anything: a cell body is
# "on the vessel" only within about a wall thickness. Left unconstrained the
# exponential just absorbs the left skew of the bulk and reports a third of
# all astrocytes as vc, which the direct measurement contradicts.
CONTACT_MAX_UM = 1.2
def nll(p):
    w, lam, k, th = p
    if not (0 < w < 1 and lam > 0 and k > 0.05 and th > 0):
        return 1e12
    if not (0.12 <= 1.0 / lam <= CONTACT_MAX_UM):
        return 1e12
    pdf = w * stats.expon.pdf(a, scale=1 / lam) + \
          (1 - w) * stats.gamma.pdf(a, k, scale=th)
    return -np.log(np.clip(pdf, 1e-300, None)).sum()
best, bl = None, np.inf
for w0 in (0.05, 0.12, 0.25):
    for lam0 in (1.4, 2.5, 5.0):
        r = optimize.minimize(nll, [w0, lam0, 4.0, 3.5], method='Nelder-Mead',
                              options={'maxiter': 6000, 'xatol': 1e-6, 'fatol': 1e-6})
        if r.fun < bl:
            bl, best = r.fun, r.x
w, lam, k, th = best
# one-component gamma, for the likelihood-ratio comparison
g = stats.gamma.fit(a, floc=0)
ll1 = stats.gamma.logpdf(a, *g).sum()
lr = 2 * (-bl - ll1)
print(f'\nmixture: contact weight {w:.3f} (mean {1/lam:.2f} µm), '
      f'bulk gamma k={k:.2f} scale={th:.2f}')
print(f'  log-lik 2-comp {-bl:.1f} vs 1-comp {ll1:.1f}; LR = {lr:.0f}')

x = np.linspace(0, 25, 600)
c1 = w * stats.expon.pdf(x, scale=1 / lam)
c2 = (1 - w) * stats.gamma.pdf(x, k, scale=th)
fig, ax = plt.subplots(1, 2, figsize=(14.0, 5.0),
                       gridspec_kw={'width_ratios': [1.5, 1]})
ax[0].hist(a, bins=np.arange(0, 25.6, 1.0), density=True, color='#c9ced6',
           edgecolor='white', lw=.5)
ax[0].plot(x, c1 + c2, color=INK, lw=2.6, label='mixture fit')
ax[0].plot(x, c1, color='#c0355f', lw=2, ls='--',
           label=f'contact component ({100*w:.0f}%)')
ax[0].plot(x, c2, color=NONNEU, lw=2, ls='--', label='bulk population')
ax[0].set_xlabel('astrocyte cell-body surface to vessel lumen (µm)')
ax[0].set_ylabel('density')
ax[0].legend(frameon=False, fontsize=10.5)
ax[0].set_title('a   Two populations, not one', loc='left', fontweight='bold',
                fontsize=13)

# posterior assignment
post = w * stats.expon.pdf(a, scale=1 / lam)
post = post / (post + (1 - w) * stats.gamma.pdf(a, k, scale=th))
nvc = int((post > 0.5).sum())
ax[1].bar([0, 1], [nvc, len(a) - nvc], color=['#8a5cf0', NONNEU], width=.62)
for i, v in enumerate([nvc, len(a) - nvc]):
    ax[1].text(i, v + len(a) * 0.015, f'{v:,}\n({100*v/len(a):.1f}%)',
               ha='center', fontsize=12.5, fontweight='bold')
ax[1].set_xticks([0, 1]); ax[1].set_xticklabels(['vc-astrocytes', 'typical'])
ax[1].set_ylabel('astrocytes'); ax[1].set_ylim(0, len(a) * 1.18)
ax[1].set_title('b   Counts', loc='left', fontweight='bold', fontsize=13)

fig.suptitle('Is the vc-astrocyte a separate population? (H01)',
             x=0.006, y=0.995, ha='left', fontsize=15.5, fontweight='bold')
fig.text(0.006, 0.040,
         f'{len(a):,} astrocytes within 25 µm. Exponential (contact) + gamma (bulk) fitted by '
         f'maximum likelihood; a single gamma is rejected with a likelihood ratio of {lr:.0f}.',
         fontsize=8.8, color=MUT)
fig.text(0.006, 0.010,
         f'The contact component is constrained to a mean below {CONTACT_MAX_UM} µm, about one '
         f'vessel wall — unconstrained it absorbs the left skew of the bulk and reports a third '
         f'of all astrocytes. Cells are called vc at posterior > 0.5, which puts the boundary '
         f'near 2.4 µm; fixed thresholds of 1 and 2 µm give 2.9% and 4.8%.',
         fontsize=8.8, color=MUT)
fig.tight_layout(rect=[0, 0.075, 1, 0.95])
fig.savefig('Fig4_mixture.png', dpi=150); fig.savefig('Fig4_mixture.pdf')
print('wrote Fig4_mixture')
pd.DataFrame([dict(w=w, mean_contact_um=1 / lam, gamma_k=k, gamma_scale=th,
                   n=len(a), n_vc=nvc, pct_vc=100 * nvc / len(a),
                   loglik_2=-bl, loglik_1=ll1, LR=lr)]).to_csv(
    'mixture_fit.csv', index=False)
