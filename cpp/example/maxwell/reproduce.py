#!/usr/bin/env python3
"""Reproduce the Maxwell eigenvalue experiments of the paper: sphere and spherical shell,
wave / Kikuchi / three-field formulations, fitted and cut (unfitted) meshes.

Requirements: numpy, scipy, matplotlib, and petsc4py + slepc4py built with MUMPS.
The C++ driver is `eigenvalues` (eigenvalues.cpp in this directory); build it first
(`make eigenvalues`, executable `build/bin/eigenvalues`).

    python reproduce.py assemble    --exe <build>/bin/eigenvalues --out results [--mesh-dir meshes]
    python reproduce.py eigenvalues --out results      # -> results/eigenvalues.csv, spectrum_summary.csv
    python reproduce.py angles      --out results      # -> results/angles.csv
    python reproduce.py tables      --out results      # -> results/tables/*.tex, figures/*.pdf
    python reproduce.py all         --exe ... --out results

`assemble` runs the driver once per case below (the matrices land in results/raw/<case>/, which
is large and not meant to be archived); `eigenvalues` and `angles` read them. `--cases a b ...`
restricts every step to the named cases, `--levels` overrides the number of mesh levels,
`--eig-levels` selects the levels solved by `eigenvalues` (default 1, h = pi/24, the level of
the tables). The sphere cases at level 3 (h = pi/96, about 1e6 unknowns for the wave formulation and
4e6 for the three-field formulation) need a large-memory machine and are not run here; their archived
results are read by `tables` from `angles_level3_cluster.csv`, if that file is in the results directory.
Levels 0-2 run on a laptop (16 GB).

The results are tidy CSV files, the data behind the tables and figures of the paper:
  reference_eigenvalues.csv  exact eigenvalues, from the roots of spherical Bessel functions
  eigenvalues.csv            every eigenvalue returned by a shift-and-invert solve, per case and level
  spectrum_summary.csv       number of unknowns, kernel and negative eigenvalues per solve
  angles.csv                 sine of the largest principal angle to the exact eigenspace, the best
                             approximation error, and the number of eigenvalues in (1e-2, 11]
"""
import argparse
import csv
import math
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import scipy.sparse as sp

HERE = Path(__file__).resolve().parent

R_BALL = math.pi / 3          # radius of the ball, outer radius of the shell
R_INNER = math.pi / 5         # inner radius of the shell
ZERO_TOL = 1e-8               # |k^2| below this belongs to the kernel (eigenvalues)
ANGLE_ZERO_TOL = 1e-6         # the same for the eigenspace angles
CLUSTERS = ("TM1", "TM2", "TE1")   # exact eigenspaces of the ball compared in `angles`


# ----------------------------------------------------------------------------------------------
# Cases: one call of the C++ driver each. geometry, method and bc are its arguments; bc = pmc is the
# PMC condition n x u = 0 of the paper (suffix pmc_strong, pmc_strong_p: imposed strongly), bc = pec the
# PEC condition n x curl u = 0, n . u = 0 (case ids ending in _pec). `levels` is
# the number of meshes, `target` and `nev` the shift and the number of eigenvalues of the
# shift-and-invert solve (the nev eigenvalues nearest the shift are returned; the target is
# chosen so that the smallest positive eigenvalues are among them). `hermitian` selects the
# indefinite Hermitian solver, which converges on the reversed-condition Kikuchi pencil where the
# non-Hermitian one stalls.
# ----------------------------------------------------------------------------------------------
@dataclass
class Case:
    id: str
    geometry: str
    method: str
    bc: str
    levels: int
    target: float
    nev: int
    hermitian: bool = False

    @property
    def sphere(self):
        return "ball" in self.geometry


CASES = [
    # sphere, cut (unfitted) meshes: Nitsche terms and ghost penalties
    Case("ball_cut_wave",       "ball", "wave",       "pmc", 3, 8., 30),
    Case("ball_cut_kikuchi",    "ball", "kikuchi",    "pmc", 3, 8., 30),
    Case("ball_cut_threefield", "ball", "threefield", "pmc", 3, 8., 30),
    # sphere, fitted meshes, n x u = 0 strong (three-field: natural)
    Case("ball_fitted_wave",       "fitted_ball", "wave",       "pmc_strong", 3, 8., 30),
    Case("ball_fitted_kikuchi",    "fitted_ball", "kikuchi",    "pmc_strong", 3, 8., 30),
    Case("ball_fitted_threefield", "fitted_ball", "threefield", "pmc",        3, 8., 30),
    # sphere, fitted meshes, n x u = 0 by Nitsche's method, p = 0 weak or strong
    Case("ball_fitted_wave_nitsche",             "fitted_ball", "wave",    "pmc",          2, 8., 30),
    Case("ball_fitted_kikuchi_nitsche_weak_p",   "fitted_ball", "kikuchi", "pmc",          2, 8., 30),
    Case("ball_fitted_kikuchi_nitsche_strong_p", "fitted_ball", "kikuchi", "pmc_strong_p", 2, 8., 30),
    # sphere, cut mesh, n x u = 0 by a Lagrange multiplier (remark in the paper)
    Case("ball_cut_wave_lagrange", "ball", "wave_lagrange", "pmc", 2, 8., 30),
    # shell, n x u = 0 with (u_h, h_h) = 0 for the harmonic field
    Case("shell_fitted_wave",       "fitted_shell", "wave",       "pmc_strong", 2, 10., 60),
    Case("shell_fitted_kikuchi",    "fitted_shell", "kikuchi",    "pmc_strong", 2, 10., 60),
    Case("shell_fitted_threefield", "fitted_shell", "threefield", "pmc",        2, 10., 60),
    Case("shell_cut_wave",          "shell", "wave",       "pmc", 2, 5., 100),
    Case("shell_cut_kikuchi",       "shell", "kikuchi",    "pmc", 2, 2., 120),
    Case("shell_cut_threefield",    "shell", "threefield", "pmc", 2, 5., 100),
    # shell, PEC conditions n x curl u = 0, n . u = 0 (the reversed conditions of the paper)
    Case("shell_cut_wave_pec",       "shell", "wave",       "pec", 2, 3., 60),
    Case("shell_cut_kikuchi_pec",    "shell", "kikuchi",    "pec", 2, 14., 30, hermitian=True),
    Case("shell_cut_threefield_pec", "shell", "threefield", "pec", 2, 3., 60),
]
BY_ID = {c.id: c for c in CASES}


# ----------------------------------------------------------------------------------------------
# Exact eigenvalues
# ----------------------------------------------------------------------------------------------
def reference_eigenvalues():
    """Rows (geometry, cluster, k2, multiplicity). Ball: TM_l (r j_l(kr))' = 0 and TE_l j_l(kr) = 0 at
    r = pi/3. Shell: the lowest family has psi = a j_l + b y_l with (r psi)' = 0 at both radii;
    the other family starts at k^2 = 59.17."""
    from scipy.optimize import brentq
    from scipy.special import spherical_jn as jn, spherical_yn as yn

    def roots(f, lo, hi, n=4000):
        xs = np.linspace(lo, hi, n)
        v = [f(x) for x in xs]
        return [brentq(f, xs[i], xs[i + 1], xtol=1e-14) for i in range(n - 1) if v[i] * v[i + 1] < 0]

    rows = []
    for l in range(1, 5):
        tm = roots(lambda x: jn(l, x) + x * jn(l, x, derivative=True), 0.1, 14)
        te = roots(lambda x: jn(l, x), 0.1, 14)
        rows += [("ball", f"TM{l}", (tm[0] / R_BALL) ** 2, 2 * l + 1), ("ball", f"TE{l}", (te[0] / R_BALL) ** 2, 2 * l + 1)]
    ball = sorted(rows, key=lambda r: r[2])[:5]

    def rd(fn, l, k, r):
        return fn(l, k * r) + k * r * fn(l, k * r, derivative=True)

    shell = []
    for l in range(1, 5):
        f = lambda k: rd(jn, l, k, R_INNER) * rd(yn, l, k, R_BALL) - rd(jn, l, k, R_BALL) * rd(yn, l, k, R_INNER)
        shell.append(("shell", f"l{l}", roots(f, 0.1, 6.5)[0] ** 2, 2 * l + 1))
    return ball + shell


def exact_list(geometry, n):
    """The first n reference eigenvalues of the geometry, repeated by multiplicity."""
    out = []
    for g, _, k2, mult in reference_eigenvalues():
        if g == ("ball" if "ball" in geometry else "shell"):
            out += [k2] * mult
    return out[:n]


# ----------------------------------------------------------------------------------------------
# Linear algebra
# ----------------------------------------------------------------------------------------------
def load_matrix(path, shape):
    i, j, v = np.loadtxt(path, unpack=True, ndmin=2)
    return sp.csr_matrix((v, (i.astype(np.int64) - 1, j.astype(np.int64) - 1)), shape=shape)


def read_layout(raw, level):
    return {k: float(v) for k, v in (line.split() for line in open(raw / f"layout_{level}.dat"))}


def petsc_matrix(M):
    from petsc4py import PETSc
    M = sp.csr_matrix(M)
    return PETSc.Mat().createAIJ(M.shape, csr=(M.indptr.astype(PETSc.IntType), M.indices.astype(PETSc.IntType), M.data))


def shift_and_invert(A, B, target, nev, hermitian=False, vectors=False, tol=None, max_it=None):
    """The nev eigenvalues of A x = k2 B x nearest target (SLEPc, MUMPS LU). Returns the sorted real
    parts and, if requested, the eigenvectors as columns."""
    from petsc4py import PETSc
    from slepc4py import SLEPc
    eps = SLEPc.EPS().create()
    eps.setOperators(petsc_matrix(A), petsc_matrix(B))
    eps.setProblemType(SLEPc.EPS.ProblemType.GHIEP if hermitian else SLEPc.EPS.ProblemType.GNHEP)
    eps.setWhichEigenpairs(SLEPc.EPS.Which.TARGET_MAGNITUDE)
    eps.setTarget(target)
    eps.setDimensions(nev)
    eps.setTolerances(tol=tol or (1e-9 if hermitian else 1e-12), max_it=max_it or (400 if hermitian else 1000))
    st = eps.getST()
    st.setType(SLEPc.ST.Type.SINVERT)
    st.getKSP().setType(PETSc.KSP.Type.PREONLY)
    st.getKSP().getPC().setType(PETSc.PC.Type.LU)
    st.getKSP().getPC().setFactorSolverType("mumps")
    eps.solve()
    xr, xi = petsc_matrix(A).createVecs()
    lam, X = [], []
    for k in range(eps.getConverged()):
        lam.append(eps.getEigenpair(k, xr, xi).real)
        if vectors:
            X.append(xr.getArray().copy())
    lam = np.array(lam)
    order = np.argsort(lam)
    return (lam[order], np.array(X)[order].T) if vectors else lam[order]


def count_eigenvalues(A, B, lo, hi):
    """Number of eigenvalues of A x = k2 B x in (lo, hi]: the change of the number of negative
    pivots of the LDL^T factorization of A - sigma B (Sylvester's law of inertia), for a symmetric
    A and positive semidefinite B."""
    from petsc4py import PETSc
    PETSc.Options()["mat_mumps_icntl_24"] = 1   # null pivot detection, required by getInertia
    neg = []
    for sigma in (lo, hi):
        M = petsc_matrix((A - sigma * B).tocsr())
        M.setOption(PETSc.Mat.Option.SYMMETRIC, True)
        pc = PETSc.PC().create()
        pc.setOperators(M)
        pc.setType(PETSc.PC.Type.CHOLESKY)
        pc.setFactorSolverType("mumps")
        pc.setUp()
        neg.append(pc.getFactorMatrix().getInertia()[0])
        pc.destroy()
        M.destroy()
    return neg[1] - neg[0]


def mass_solver(M):
    """Direct solves with M (MUMPS)."""
    from petsc4py import PETSc
    ksp = PETSc.KSP().create()
    ksp.setOperators(petsc_matrix(M))
    ksp.setType(PETSc.KSP.Type.PREONLY)
    ksp.getPC().setType(PETSc.PC.Type.LU)
    ksp.getPC().setFactorSolverType("mumps")
    ksp.setUp()
    x, b = ksp.getOperators()[0].createVecs()

    def solve(rhs):
        b.setArray(rhs)
        ksp.solve(b, x)
        return x.getArray().copy()
    return solve


# ----------------------------------------------------------------------------------------------
# Steps
# ----------------------------------------------------------------------------------------------
def selected(args):
    return [BY_ID[c] for c in args.cases] if args.cases else CASES


def step_assemble(args):
    for c in selected(args):
        raw = Path(args.out) / "raw" / c.id
        levels = args.levels or c.levels
        if all((raw / f"matrix_B_{j}.dat").exists() for j in range(levels)) and not args.force:
            print(f"{c.id}: matrices exist, skipping (--force to rerun)")
            continue
        cmd = [str(args.exe), c.geometry, c.method, c.bc, str(raw), str(levels), str(args.mesh_dir)]
        print(" ".join(cmd), flush=True)
        subprocess.run(cmd, check=True)


def solve_case(c, level, raw):
    lay = read_layout(raw, level)
    n = int(lay["n_A"])
    A, B = load_matrix(raw / f"matrix_A_{level}.dat", (n, n)), load_matrix(raw / f"matrix_B_{level}.dat", (n, n))
    return A, B, lay


def step_eigenvalues(args):
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    with open(out / "reference_eigenvalues.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["geometry", "cluster", "k2", "multiplicity"])
        for g, name, k2, mult in reference_eigenvalues():
            w.writerow([g, name, f"{k2:.10f}", mult])
    eig_rows, sum_rows = [], []
    for c in selected(args):
        raw = out / "raw" / c.id
        for level in args.eig_levels:
            if not (raw / f"matrix_B_{level}.dat").exists():
                continue
            A, B, lay = solve_case(c, level, raw)
            lam = shift_and_invert(A, B, c.target, c.nev, hermitian=c.hermitian)
            kernel = np.abs(lam) < ZERO_TOL
            k2 = lam[~kernel]
            print(f"{c.id} level {level}: {A.shape[0]} unknowns, {len(lam)} eigenvalues returned, "
                  f"{kernel.sum()} in the kernel, {(k2 < 0).sum()} negative", flush=True)
            sum_rows.append([c.id, level, f"{lay['h']:.10f}", A.shape[0], c.target, c.nev, int(kernel.sum()), int((k2 < 0).sum())])
            for r, v in enumerate(k2, start=1):
                eig_rows.append([c.id, c.geometry, c.method, c.bc, level, f"{lay['h']:.10f}", A.shape[0], c.target, c.nev, r, f"{v:.8f}"])
    merge_csv(out / "eigenvalues.csv", ["case", "geometry", "method", "bc", "level", "h", "ndof", "target", "nev", "rank", "k2"],
              eig_rows, key=(0, 4))
    merge_csv(out / "spectrum_summary.csv", ["case", "level", "h", "ndof", "target", "nev", "n_kernel", "n_negative"], sum_rows, key=(0, 1))


def merge_csv(path, header, rows, key):
    """Write rows into path, replacing the existing rows with the same (case, level) key."""
    old = []
    if Path(path).exists():
        with open(path, newline="") as f:
            old = list(csv.reader(f))[1:]
    new_keys = {(r[key[0]], str(r[key[1]])) for r in rows}
    kept = [r for r in old if (r[key[0]], r[key[1]]) not in new_keys]
    with open(path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(header)
        w.writerows(sorted(kept + [[str(x) for x in r] for r in rows], key=lambda r: (r[key[0]], int(r[key[1]]))))


def angle_data(raw, level):
    lay = read_layout(raw, level)
    nu, off = int(lay["n_u"]), int(lay["u_offset"])
    M = load_matrix(raw / f"mass_{level}.dat", (nu, nu))
    exact = np.fromfile(raw / f"exact_{level}.bin").reshape(-1, nu).T          # (u_m, phi_i), one column per mode
    gram = [line.split() for line in open(raw / f"gram_{level}.dat").read().strip().split("\n")]
    names = np.array(gram[-1])
    G = np.array(gram[:-1], dtype=float)
    return nu, off, M, exact, G, names


def step_angles(args):
    out = Path(args.out)
    k2_exact = {n: k2 for g, n, k2, _ in reference_eigenvalues() if g == "ball"}
    rows = []
    for c in selected(args):
        if not c.sphere or c.id.endswith("lagrange") or "nitsche" in c.id:
            continue
        raw = out / "raw" / c.id
        for level in range(args.levels or c.levels):
            if not (raw / f"exact_{level}.bin").exists():
                continue
            A, B, lay = solve_case(c, level, raw)
            nu, off, M, b0, G, names = angle_data(raw, level)
            sl = slice(off, off + nu)

            # Modes around each exact cluster; a mode already spanned by kept modes of the same eigenvalue is dropped.
            lam, X = np.zeros(0), np.zeros((A.shape[0], 0))
            for cl in CLUSTERS:
                lt, Xt = shift_and_invert(A, B, k2_exact[cl], 30, vectors=True)
                for k in range(len(lt)):
                    same = np.abs(lam - lt[k]) <= 1e-8 * max(abs(lt[k]), 1.)
                    if same.any():
                        Y = X[:, same]
                        coef = np.linalg.lstsq(Y, Xt[:, k], rcond=None)[0]
                        if np.linalg.norm(Xt[:, k] - Y @ coef) < 1e-3 * np.linalg.norm(Xt[:, k]):
                            continue
                    lam, X = np.append(lam, lt[k]), np.column_stack([X, Xt[:, k]])
            keep = np.abs(lam) > ANGLE_ZERO_TOL
            lam, Xu = lam[keep], X[sl][:, keep]

            def sin_to(y, idx):
                coef = b0[:, idx].T @ y
                nn = y @ (M @ y)
                return math.sqrt(max(nn - coef @ np.linalg.solve(G[np.ix_(idx, idx)], coef), 0.) / nn)

            shift = 1e-14 * M.diagonal().max() * sp.identity(nu, format="csc")   # a few DoFs live on cuts with |Omega cap K| = 0
            solve_M = mass_solver(M + shift)
            n_interval = count_eigenvalues(A, B, 1e-2, 11.) if c.method != "kikuchi" else ""
            for cl in CLUSTERS:
                idx = np.where(names == cl)[0]
                d = len(idx)
                s = np.array([sin_to(Xu[:, k], idx) for k in range(Xu.shape[1])])
                pick = np.argsort(s)[:d]
                Xc = Xu[:, pick]
                Lx = np.linalg.cholesky(Xc.T @ (M @ Xc))
                Lu = np.linalg.cholesky(G[np.ix_(idx, idx)])
                cos = np.linalg.svd(np.linalg.solve(Lx, Xc.T @ b0[:, idx]) @ np.linalg.inv(Lu).T, compute_uv=False)
                gap = math.sqrt(max(1 - cos.min() ** 2, 0.))
                bU = b0[:, idx]
                PU = bU.T @ np.column_stack([solve_M(bU[:, i]) for i in range(d)])
                cos = np.sqrt(np.clip(np.linalg.eigvalsh(np.linalg.solve(Lu, np.linalg.solve(Lu, PU).T)), 0, 1))
                best = math.sqrt(max(1 - cos.min() ** 2, 0.))
                rows.append([c.id, level, f"{lay['h']:.10f}", A.shape[0], cl, f"{k2_exact[cl]:.10f}", f"{gap:.6e}", f"{best:.6e}",
                             n_interval if cl == CLUSTERS[0] else ""])
                print(f"{c.id} level {level} {cl}: gap {gap:.4e}, best {best:.4e}"
                      + (f", {n_interval} eigenvalues in (1e-2, 11]" if cl == CLUSTERS[0] and n_interval != "" else ""), flush=True)
    merge_csv(out / "angles.csv", ["case", "level", "h", "ndof", "cluster", "k2_exact", "sin_theta", "best_approximation", "n_eig_in_0.01_11"],
              rows, key=(0, 1)) if rows else None


# ----------------------------------------------------------------------------------------------
# Tables and figures from the CSV files
# ----------------------------------------------------------------------------------------------
def read_eigenvalues(out):
    data = {}
    with open(Path(out) / "eigenvalues.csv", newline="") as f:
        for r in csv.DictReader(f):
            data.setdefault((r["case"], int(r["level"])), []).append(float(r["k2"]))
    return data


def smallest_positive(data, case, level, n):
    v = sorted(x for x in data.get((case, level), []) if x > 0)
    return v[:n] + [None] * (n - len(v[:n]))


def fmt(x, digits=6):
    return "--" if x is None else f"{x:.{digits}f}"


def tabular(spec, header, rows):
    lines = [f"\\begin{{tabular}}{{{spec}}}", "  " + " & ".join(header) + " \\\\\\hline"]
    lines += ["  " + " & ".join(r) + " \\\\" for r in rows]
    lines.append("\\end{tabular}")
    return "\n".join(lines) + "\n"


def step_tables(args):
    out = Path(args.out)
    tdir = out / "tables"
    tdir.mkdir(exist_ok=True)
    data = read_eigenvalues(out)
    level = args.table_level
    n = 11

    def columns(pairs, ref):
        cols = [[f"{x:.6f}" for x in ref]]
        for case in pairs:
            cols.append([fmt(x) for x in smallest_positive(data, case, level, n)])
        return cols

    def write(name, text):
        (tdir / name).write_text(text)
        print(f"wrote {tdir / name}")

    def combine(cols, header, spec):
        write_rows = [list(r) for r in zip(*cols)]
        return tabular(spec, header, [[c for c in r] for r in write_rows])

    # sphere: fitted and cut, three formulations
    ref = exact_list("ball", n)
    cases = ["ball_fitted_wave", "ball_cut_wave", "ball_fitted_kikuchi", "ball_cut_kikuchi", "ball_fitted_threefield", "ball_cut_threefield"]
    if all((c, level) in data for c in cases):
        write("sphere_eigenvalues.tex", combine(columns(cases, ref),
              ["Reference", "Wave (FEM)", "Wave (CutFEM)", "Kikuchi (FEM)", "Kikuchi (CutFEM)", "Three-field (FEM)", "Three-field (CutFEM)"],
              "c||c|c||c|c||c|c"))

    # sphere, fitted, Nitsche: smallest eigenvalue of each of the first three clusters
    cases = ["ball_fitted_wave_nitsche", "ball_fitted_kikuchi_nitsche_weak_p", "ball_fitted_kikuchi_nitsche_strong_p"]
    if all((c, level) in data for c in cases):
        ref3 = [k2 for g, _, k2, _ in reference_eigenvalues() if g == "ball"][:3]
        cols = [[fmt(x) for x in ref3]]
        for case in cases:
            v = smallest_positive(data, case, level, 11)
            cols.append([fmt(v[0]), fmt(v[3]), fmt(v[8])])     # clusters of multiplicity 3, 5, 3
        write("sphere_fitted_nitsche.tex", combine(cols, ["Reference", "Wave (FEM)", "Kikuchi, weak $p$", "Kikuchi, strong $p$"], "cccc"))

    # shell
    ref = exact_list("shell", n)
    cases = ["shell_fitted_wave", "shell_cut_wave", "shell_fitted_kikuchi", "shell_cut_kikuchi", "shell_fitted_threefield", "shell_cut_threefield"]
    if all((c, level) in data for c in cases):
        write("shell_eigenvalues.tex", combine(columns(cases, ref),
              ["Reference", "Wave (FEM)", "Wave (CutFEM)", "Kikuchi (FEM)", "Kikuchi (CutFEM)", "Three-field (FEM)", "Three-field (CutFEM)"],
              "c||c|c||c|c||c|c"))
    cases = ["shell_cut_wave_pec", "shell_cut_kikuchi_pec", "shell_cut_threefield_pec"]
    if all((c, level) in data for c in cases):
        write("shell_reversed_eigenvalues.tex", combine(columns(cases, ref),
              ["Reference", "Wave (CutFEM)", "Kikuchi (CutFEM)", "Three-field (CutFEM)"], "c||c|c|c"))

    # eigenspace angles: robustness table and figure. Level 3 (h = pi/96) cannot be recomputed on a laptop;
    # if `angles_level3_cluster.csv` (archived cluster results, same columns) is in the results directory it
    # supplies that column, and a count that did not come from an exhaustive inertia count is marked with *.
    rows = []
    for name in ("angles.csv", "angles_level3_cluster.csv"):
        if (out / name).exists():
            rows += list(csv.DictReader(open(out / name, newline="")))
    if rows:
        tm1 = {(r["case"], int(r["level"])): r for r in rows if r["cluster"] == "TM1"}
        levels = sorted({lv for _, lv in tm1})

        def series(case, key):
            return [float(tm1[(case, lv)][key]) if (case, lv) in tm1 and tm1[(case, lv)][key] != "" else None for lv in levels]

        def three(x):
            return "--" if x is None else f"{x:#.3g}"

        def count(case):
            cells = []
            for lv, x in zip(levels, series(case, "n_eig_in_0.01_11")):
                star = "$^{*}$" if tm1.get((case, lv), {}).get("n_eig_source", "").startswith("targeted") else ""
                cells.append("--" if x is None else f"{int(x)}{star}")
            return cells

        h = [f"$\\pi/{12 * 2 ** lv}$" for lv in levels]
        body = []
        for label, case in (("Wave", "ball_cut_wave"), ("Three-field", "ball_cut_threefield")):
            if case not in {c for c, _ in tm1}:
                continue
            body.append([f"{label}: eigenspace error $\\sin\\theta$"] + [three(x) for x in series(case, "sin_theta")])
            body.append([f"{label}: best-approximation error"] + [three(x) for x in series(case, "best_approximation")])
            body.append([f"\\# {label} eigenvalues in $(10^{{-2}},11]$"] + count(case))
        if body:
            write("sphere_robustness.tex", tabular("l" + "c" * len(levels), ["$h$"] + h, body))
        make_figure(tm1, levels, out)


def make_figure(tm1, levels, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    hs = [math.pi / (12 * 2 ** lv) for lv in levels]
    panels = [("Fitted", ["ball_fitted_wave", "ball_fitted_kikuchi", "ball_fitted_threefield"], 0.8),
              ("Unfitted", ["ball_cut_wave", "ball_cut_kikuchi", "ball_cut_threefield"], 0.6)]
    styles = [("Wave", "s", "C2"), ("Kikuchi", "o", "C3"), ("3-field", "^", "C0")]
    if not all((c, lv) in tm1 for _, cs, _ in panels for c in cs for lv in levels[:3]):
        return
    fig, axes = plt.subplots(1, 2, figsize=(13, 5), sharey=True)
    for ax, (title, cs, slope) in zip(axes, panels):
        ax.set_title(title, fontsize=26)
        for case, (label, marker, color) in zip(cs, styles):
            ax.loglog(hs[:3], [float(tm1[(case, lv)]["sin_theta"]) for lv in levels[:3]], marker=marker, label=label,
                      markersize=15, markeredgewidth=1, markerfacecolor="None", color=color)
        ax.loglog(hs[:3], slope * np.array(hs[:3]), label=r"$\mathcal{O}(h)$", color="black")
        ax.set_xlabel(r"$h$")
        ax.grid()
        ax.set_xlim([0.05, 0.35])
        ax.set_ylim([1e-2, 1.5])
    axes[0].set_ylabel(r"$\sin\theta$")
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncols=4, bbox_to_anchor=(0.5, -0.1), fontsize=20, frameon=False)
    fig.tight_layout()
    (out / "figures").mkdir(exist_ok=True)
    fig.savefig(out / "figures" / "sphere_eigen_combined.pdf", bbox_inches="tight")
    print(f"wrote {out / 'figures' / 'sphere_eigen_combined.pdf'}")


# ----------------------------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("step", choices=["assemble", "eigenvalues", "angles", "tables", "all"])
    ap.add_argument("--out", default="results", help="results directory (default: results)")
    ap.add_argument("--exe", help="the eigenvalues driver (default: <repository>/build/bin/eigenvalues, if this script is in cpp/example/maxwell)")
    ap.add_argument("--mesh-dir", default=str(HERE / "meshes"),
                    help="directory with spherical_shell_<level>.mesh and ball_<level>.mesh (default: meshes next to this script)")
    ap.add_argument("--cases", nargs="*", help="restrict to these case ids")
    ap.add_argument("--levels", type=int, help="number of mesh levels (default: per case)")
    ap.add_argument("--eig-levels", type=int, nargs="*", default=[1], help="levels solved by `eigenvalues` (default: 1)")
    ap.add_argument("--table-level", type=int, default=1, help="level shown in the eigenvalue tables (default: 1, h = pi/24)")
    ap.add_argument("--force", action="store_true", help="reassemble even if the matrices exist")
    args = ap.parse_args()
    if args.cases:
        unknown = [c for c in args.cases if c not in BY_ID]
        if unknown:
            sys.exit(f"unknown cases {unknown}; known: {', '.join(BY_ID)}")
    if args.step in ("assemble", "all"):
        if not args.exe:
            default = HERE.parents[2] / "build" / "bin" / "eigenvalues"
            if not default.exists():
                sys.exit("--exe <path to the eigenvalues executable> is required for the assemble step")
            args.exe = default
        args.mesh_dir = Path(args.mesh_dir).resolve()
        step_assemble(args)
    if args.step in ("eigenvalues", "all"):
        step_eigenvalues(args)
    if args.step in ("angles", "all"):
        step_angles(args)
    if args.step in ("tables", "all"):
        step_tables(args)


if __name__ == "__main__":
    main()
