"""Writes table.txt from the outputs in G0W0_band_gaps: crystal, version, k-point mesh, smallest direct G0W0@PBE gap at L, Gamma and X (eV),
run time (s) and memory per MPI process (MiB). L, Gamma and X are points of every even mesh, the 3x3x3 mesh (MgO) contains only Gamma."""
import os, re
special = {(0.5, 0.5, 0.5), (0.0, 0.0, 0.0), (0.5, 0.0, 0.5)}  # L, Gamma, X
for crystal in sorted(os.listdir("G0W0_band_gaps/current_master")):
    for name, folder in (("before", "current_master"), ("after", "this_pull_request")):
        for n in (3, 4, 6, 8, 10):
            path = f"G0W0_band_gaps/{folder}/{crystal}/{n}x{n}x{n}/"
            if not os.path.isdir(path): continue
            gaps = []
            for block in open(path + "bandstructure_SCF_and_G0W0").read().split("kpoint:")[1:]:
                k = tuple(float(x) for x in re.search(r"coordinate:\s+(\S+)\s+(\S+)\s+(\S+)", block).groups())
                if k not in special or (n % 2 == 1 and any(k)): continue  # odd meshes contain only Gamma
                energy = {o: [float(l.split()[7]) for l in block.split("\n") if f"({o})" in l] for o in ("occ", "vir")}
                gaps.append(min(energy["vir"]) - max(energy["occ"]))
            out = open(path + "a.out", errors="replace").read()
            time = re.search(r"(?m)^ CP2K  .*?(\S+)$", out)[1]
            memory = re.search(r"Estimated peak process memory.*?(\S+)$", out, re.M)[1]
            print(crystal, name, n, f"{min(gaps):.3f}", time, memory)
