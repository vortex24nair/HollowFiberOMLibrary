"""Regenerate docs/images/validation_summary.png from validation/results_*.json."""
import json, os
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__)); V = os.path.join(HERE, '..', '..', 'validation')
B, O, TXT, SEC, GRID = '#257de0', '#f47230', '#191919', '#666666', '#e6e6e6'
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 10, 'axes.edgecolor': '#bbbbbb', 'axes.labelcolor': TXT,
                     'xtick.color': SEC, 'ytick.color': SEC, 'axes.titleweight': 'bold', 'axes.titlesize': 11})
def parity(ax, lo, hi, band=0.1):
    ax.plot([lo, hi], [lo, hi], color='#888888', lw=1, zorder=1)
    ax.fill_between([lo, hi], [lo*(1-band), hi*(1-band)], [lo*(1+band), hi*(1+band)], color='#f0f0f0', zorder=0, lw=0)
    ax.set_xlim(lo, hi); ax.set_ylim(lo, hi); ax.set_aspect('equal')
    x = lo + 0.78*(hi-lo); ax.text(x, x*(1-band) - 0.03*(hi-lo), '±%d %% band' % (band*100), color=SEC, ha='left', va='top', fontsize=8)
def style(ax):
    ax.grid(color=GRID, lw=0.8); ax.set_axisbelow(True)
    for s in ['top', 'right']: ax.spines[s].set_visible(False)
mk = dict(s=46, edgecolors='white', linewidths=1.2, zorder=3)
fig, axs = plt.subplots(2, 2, figsize=(10.5, 9.4))
# (a) DCMD flux
d = json.load(open(os.path.join(V, 'results_dcmd.json')))
J = [r['J'] for r in d['rows']]; Jm = [r['J_m'] for r in d['rows']]
ax = axs[0, 0]; parity(ax, 0.8, 6.5); ax.scatter(J, Jm, color=B, **mk); style(ax)
ax.set_title('Membrane distillation: Hylle et al. 2023', loc='left')
ax.set_xlabel('measured flux, kg/(m² h)'); ax.set_ylabel('model flux, kg/(m² h)')
ax.text(0.04, 0.96, '14 runs, blind\nR² = %.3f, mean error %.1f %%' % (d['stats']['R2_J'], d['stats']['MAPE_J']),
        transform=ax.transAxes, va='top', color=TXT, fontsize=9)
# (b) DCMD outlet temperatures
ax = axs[0, 1]; parity(ax, 15, 62, band=0.0)
ax.scatter([r['Tfo'] for r in d['rows']], [r['Tfo_m'] for r in d['rows']], color=B, label='feed outlet', **mk)
ax.scatter([r['Tpo'] for r in d['rows']], [r['Tpo_m'] for r in d['rows']], color=O, marker='s', label='permeate outlet', **mk)
style(ax); ax.set_title('Same runs: outlet temperatures', loc='left')
ax.set_xlabel('measured, °C'); ax.set_ylabel('model, °C'); ax.legend(frameon=False, loc='lower right')
ax.text(0.04, 0.96, 'R² = %.3f / %.3f\nmean error %.2f / %.2f K' % (d['stats']['R2_Tfo'], d['stats']['R2_Tpo'], d['stats']['MAE_Tfo'], d['stats']['MAE_Tpo']),
        transform=ax.transAxes, va='top', color=TXT, fontsize=9)
for t in ax.texts:
    if t.get_text().startswith('±'): t.set_visible(False)
# (c) RO permeate flow
s = json.load(open(os.path.join(V, 'results_ro_sekino.json')))
full = [r for r in s['full (FCP-equivalent)']['rows'] if r['Q'] is not None]
nc = [r for r in s['no concentration polarization (Sekino NC)']['rows'] if r['Q'] is not None]
ax = axs[1, 0]; parity(ax, 0, 3.2)
ax.scatter([r['Q'] for r in full], [r['Q_m'] for r in full], color=B, label='full model', **mk)
ax.scatter([r['Q'] for r in nc], [r['Q_m'] for r in nc], color=O, marker='s', label='polarization switched off', **mk)
style(ax); ax.set_title('Reverse osmosis: Sekino 1995 (Toyobo HR8355)', loc='left')
ax.set_xlabel('measured permeate, 10⁻⁴ m³/s'); ax.set_ylabel('model permeate, 10⁻⁴ m³/s'); ax.legend(frameon=False, loc='lower right')
ax.text(0.04, 0.96, '15 points, blind\nfull model: mean error %.1f %%\nno polarization: %.0f %%' % (
    s['full (FCP-equivalent)']['stats']['MAPE_flux'], s['no concentration polarization (Sekino NC)']['stats']['MAPE_flux']),
        transform=ax.transAxes, va='top', color=TXT, fontsize=9)
# (d) VMD
v = json.load(open(os.path.join(V, 'results_vmd.json')))['rows']
u = [r['u'] for r in v]
ax = axs[1, 1]
ax.plot(u, [r['model'] for r in v], color=B, lw=2, marker='o', ms=6, mec='white', mew=1.2, label='this library', zorder=3)
ax.plot(u, [r['oh'] for r in v], color=O, lw=2, ls='--', marker='s', ms=6, mec='white', mew=1.2, label='Oh et al. 2025 model', zorder=3)
ax.scatter(u, [r['meas'] for r in v], color=TXT, s=40, marker='D', zorder=4, label='measured (Bui et al. 2022)')
style(ax); ax.set_title('Vacuum dehumidification: Bui et al. 2022', loc='left')
ax.set_xlabel('air velocity in the fibers, m/s (pairing assumed)'); ax.set_ylabel('outlet humidity ratio, g/kg')
ax.set_ylim(0, 11); ax.legend(frameon=False, loc='lower right')
fig.tight_layout(h_pad=2.5, w_pad=2.5)
fig.savefig(os.path.join(HERE, 'validation_summary.png'), dpi=150, facecolor='white')
print('ok')
