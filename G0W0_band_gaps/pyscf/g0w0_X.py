"""G0W0@PBE gap and RPA energies of a crystal with PySCF (all electrons, Gaussian density fitting), basis set and cell of the CP2K input.
Usage: g0w0.py <a.inp> <nk>"""
import re, sys
import numpy as np
from pyscf.pbc import gto, dft, df
from pyscf.pbc.dft import gen_grid
from pyscf.pbc.gw import krgw_ac
f, nk = sys.argv[1], int(sys.argv[2]); eV = 27.211386
text = open(f).read()
def basis(el):
    l = [x.split() for x in re.search(r"&KIND %s\n.*?&BASIS ORB\n(.*?)&END BASIS" % el, text, re.S)[1].strip().split("\n")]
    return [[int(l[1+2*i][1]), [float(l[2+2*i][0]), 1.0]] for i in range(int(l[0][0]))]
cell = gto.Cell(); c = text[text.index("&CELL"):]
cell.a = np.array([[float(v) for v in re.search(r"(?m)^\s*%s\s+(\S+)\s+(\S+)\s+(\S+)" % x, c).groups()] for x in "ABC"])
at = [x.split() for x in re.search(r"SCALED\n(.*?)&END COORD", text, re.S)[1].strip().split("\n")]
cell.atom = [[x[0], tuple(np.array(x[1:4], float) @ cell.a)] for x in at]
cell.basis = {x[0]: basis(x[0]) for x in at}
cell.verbose = 4; cell.precision = 1e-9; cell.build()
kpts = cell.make_kpts([nk]*3)
mf = dft.KRKS(cell, kpts); mf.with_df = df.GDF(cell, kpts); mf.with_df.auxbasis = "def2-universal-jkfit" if len(sys.argv) < 4 else "def2-tzvp-ri"
mf.with_df._j_only = False; mf.with_df.build(j_only=False); mf.grids = gen_grid.BeckeGrids(cell); mf.grids.level = 4; mf.xc = "pbe"; mf.conv_tol = 1e-8; mf.kernel()
s = cell.get_scaled_kpts(kpts) % 1.0; ix = int(np.argmin(np.abs(s - np.array([0.5, 0.0, 0.5])).sum(1))); print("k-point X:", s[ix]); n = cell.nelectron//2
for fc in (True, False):
    gw = krgw_ac.KRGWAC(mf); gw.linearized = False; gw.ac = "pade"; gw.fc = fc
    gw.kernel(kptlist=[ix], orbs=range(n-1, n+1))
    e = np.array(gw.mo_energy)[ix]*eV
    print("RESULT", f, "k", nk, "finite-size correction", fc, "G0W0 gap at X %.3f PBE %.3f" % (e[n]-e[n-1], (mf.mo_energy[ix][n]-mf.mo_energy[ix][n-1])*eV), flush=True)
