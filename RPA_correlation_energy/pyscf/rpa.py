"""RPA correlation energy of a crystal with PySCF (all electrons, Gaussian density fitting), basis set and cell of the CP2K input.
Usage: rpa.py <a.inp> <nk> <number of core bands left out of the density response>"""
import re, sys
import numpy as np
from pyscf.pbc import gto, dft, df
from pyscf.pbc.dft import gen_grid
from pyscf.pbc.gw import krpa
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
mf = dft.KRKS(cell, kpts); mf.with_df = df.GDF(cell, kpts); mf.with_df.auxbasis = "def2-tzvp-ri"
mf.with_df._j_only = False; mf.with_df.build(j_only=False); mf.grids = gen_grid.BeckeGrids(cell); mf.grids.level = 4; mf.xc = "pbe"; mf.conv_tol = 1e-8; mf.kernel()
n_core = int(sys.argv[3])               # bands left out of the polarizability
r = krpa.KRPA(mf, frozen=n_core) if n_core else krpa.KRPA(mf)
r.kernel()
print("RESULT", f, "k", nk, "bands left out", n_core, "E_c^RPA %.6f Ha per cell" % r.e_corr, "E_tot %.6f" % r.e_tot, flush=True)
