# Figures of the pull request. table.txt: smallest direct gap at L, Gamma and X against the k-point mesh, run time and memory of G0W0; rpa_cost.txt: the same for RPA energies
import re, matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator
plt.rcParams.update({'font.family': 'Liberation Sans', 'font.size': 9, 'mathtext.fontset': 'custom', 'mathtext.it': 'Liberation Sans:italic', 'mathtext.rm': 'Liberation Sans'})
D = {}                                  # crystal program mesh gap time memory
for l in open('table.txt'):
    c, p, k, g, t, m = l.split(); D[c, p, int(k)] = (float(g), float(t), float(m))
names = ['Si', 'AlP', 'BN', 'C', 'LiH', 'LiF', 'NaF', 'NaCl', 'MgO', 'MgS']; K = (4, 6, 8, 10)
style = {'before': ('Current CP2K master', dict(color='tab:red', marker='s', ls='--')), 'after': ('This pull request', dict(color='tab:blue', marker='o', ls='-'))}
pyscf = {'LiF': (4, 13.798), 'MgO': (3, 9.053), 'LiH': (4, 5.311)}  # smallest direct gap from PySCF: k-point mesh, eV
leg = dict(frameon=True, fancybox=False, edgecolor='black', facecolor='white', framealpha=1)
def grid(a): a.grid(True, color='0.85', lw=0.5); a.grid(True, which='minor', color='0.93', lw=0.3); a.set_axisbelow(True)
def gaps():
    fig, ax = plt.subplots(2, 5, figsize=(7.2, 4.0), sharex=True)
    for i, c in enumerate(names):
        a = ax.flat[i]; ys = []
        for p, (lab, st) in style.items():
            q = [(k, D[c, p, k][0]) for k in (3, *K) if (c, p, k) in D]; ys += [v for _, v in q]
            if q: a.plot(*zip(*q), label=lab, ms=4, lw=1.2, **st)
        if c in pyscf: a.plot(*pyscf[c], 'kD', ms=4, label='PySCF', zorder=5); ys.append(pyscf[c][1])
        m = (max(ys) + min(ys))/2; h = max(0.4, 0.65*(max(ys) - min(ys))); a.set_ylim(m - h, m + h)
        a.yaxis.set_major_locator(MultipleLocator(0.2 if h < 0.6 else 1)); a.yaxis.set_minor_locator(MultipleLocator(0.1))
        a.set_xticks(K); a.set_xticks((3, 5, 7, 9), minor=True); a.set_xlim(2.4, 10.8); grid(a); a.set_title(f'({"abcdefghij"[i]}) {names[i]}', loc='left', fontsize=9)
    fig.supylabel(r'Smallest direct G$_0$W$_0$@PBE gap at L, $\Gamma$ or X (eV)', fontsize=9); fig.supxlabel('$N$ of the $N$ × $N$ × $N$ $k$-point mesh', fontsize=9)
    fig.legend(*ax[1, 0].get_legend_handles_labels(), loc='upper center', ncol=3, **leg)
    fig.tight_layout(rect=(0, 0, 1, 0.93), w_pad=0.5); fig.savefig('gaps.png', dpi=200)
def cost():
    fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.5)); x = range(len(names))
    for i, (j, lab, s) in enumerate(((1, '(a) G$_0$W$_0$@PBE, 10×10×10 $k$-points: run time (s)', 50), (2, '(b) Memory per MPI process (MiB)', 500))):
        for p, off in (('before', -0.2), ('after', 0.2)):
            ax[i].bar([y + off for y in x], [D[c, p, 10][j] if (c, p, 10) in D else 0 for c in names], 0.4, color=style[p][1]['color'], label=style[p][0])
        ax[i].set_xticks(list(x), names, fontsize=8); ax[i].yaxis.set_major_locator(MultipleLocator(s)); grid(ax[i]); ax[i].set_title(lab, loc='left', fontsize=9)
        ax[i].set_ylim(0, 1.55*max(v[j] for (c, p, k), v in D.items() if k == 10))
    ax[0].legend(loc='upper left', **leg); fig.tight_layout(); fig.savefig('run_time_and_memory.png', dpi=200)
def rpa_cost():
    # rpa_cost.txt: crystal, run time (s) and memory per MPI process (MiB) of the current master, then of this pull request
    R = [l.split() for l in open('rpa_cost.txt')]; fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.3))
    for i, (j, lab, s) in enumerate(((1, '(a) RPA energy, 4×4×4 $k$-points: run time (s)', 50), (2, '(b) Memory per MPI process (MiB)', 500))):
        for p, off, n in (('before', -0.2, 0), ('after', 0.2, 2)):
            ax[i].bar([x + off for x in range(len(R))], [float(r[j + n]) for r in R], 0.4, color=style[p][1]['color'], label=style[p][0])
        ax[i].set_xticks(range(len(R)), [r[0] for r in R]); ax[i].yaxis.set_major_locator(MultipleLocator(s)); grid(ax[i]); ax[i].set_title(lab, loc='left', fontsize=9)
        ax[i].set_ylim(0, 1.5*max(float(r[j + n]) for r in R for n in (0, 2)))
    ax[0].legend(loc='upper left', **leg); fig.tight_layout(); fig.savefig('rpa_run_time_and_memory.png', dpi=200)
def correlation():
    # correlation_energy.txt: crystal, E_c^RPA (Ha) of PySCF, current master, this pull request
    E = [l.split() for l in open('correlation_energy.txt')]; E.sort(key=lambda e: float(e[1])); eV = 27.211386
    fig, a = plt.subplots(figsize=(3.6, 2.7))
    for j, (lab, col, off) in enumerate((('PySCF', 'black', -0.27), ('Current CP2K master', 'tab:red', 0), ('This pull request', 'tab:blue', 0.27))):
        a.bar([i + off for i in range(len(E))], [-float(e[j + 1])*eV for e in E], 0.27, color=col, label=lab)
    a.set_xticks(range(len(E)), [e[0] for e in E]); a.yaxis.set_major_locator(MultipleLocator(2)); a.set_ylim(0, 14)
    a.set_ylabel('$-E$$_c$ of RPA per cell (eV),\n3×3×3 $k$-points'); grid(a); a.legend(loc='upper right', **leg); fig.tight_layout(); fig.savefig('correlation_energy.png', dpi=200)
if __name__ == '__main__': gaps(); cost(); rpa_cost(); correlation()
