# basisopt: basis-set tools driven by the X2CAMF atomic SCF

Branch `basis-opt` (worktree `~/apps/x2camf-basis`).  The library is built in the worktree
(`build/`, copied to `x2camf/libx2camf.*.so`); use it with

    source ~/scr4/zmr_runs/basis_opt/env.sh     # PYTHONPATH=$HOME/apps/x2camf-basis

Build (the submodules are not checked out in a linked worktree, so point cmake at the
copies of the main checkout): see `~/scr4/zmr_runs/basis_opt/build_logs/build.sh`.

## What was added to X2CAMF

`libx2camf.atom_scf` (executables/pyx2camf.cpp): one atomic SCF that returns the SCF energy
and, per kappa block, spinor energies, coefficients, occupations, overlap, Fock, h1e and
density.  `scf_type` 0 = 4c DHF (DC, +Gaunt, +gauge, or spin-free), 1 = X2C-1e HF,
2 = X2C-1e HF with the X2CAMF spin-orbit integrals of a 4c DHF in the one-electron
Hamiltonian.  Nothing in `src/` was changed (one accessor `is_converged()` in dhf_sph.h).

Pitfalls of the library interface (handled by `engine.flatten`):
* the primitives must be grouped by l (the constructor counts the primitives of each l and
  then takes the exponents consecutively), and every l up to lmax must be present;
* the occupation file defaults to a file called `input` in the current directory
  (`%occAMFI_<EL>`); the engine always passes its own file name.

## engine.py

    from basisopt import engine
    prims = engine.prims_from_pyscf('O', 'aug-cc-pvtz')      # {l: [exponents]}
    r = engine.atom('O', prims, 'dcb', gau_nuc=True)          # 4c Dirac-Coulomb-Breit
    r.e_scf; r.so_splitting(2, 1); r.eps(2, 1, 3); r.r_power(2, 1, 3, -3); r.occupied()

Hamiltonians: dc, dcg, dcb, sfdc, sfx2c1e, x2c1e, x2camf, x2camf-g, x2camf-b.
Open shells: by default the plain fractional-occupation SCF (electrons spread over the
l shell; the spinor energies are meaningful, the total energy contains the self-interaction
of fractional occupations and is NOT a state energy).  `aoc=True` gives the
average-of-configuration SCF (proper energy; its orbital energies are not meaningful, the
code says so itself).  Use the default for spin-orbit splittings, `aoc=True` for energies
and for contraction coefficients.

## optimize.py

    python -m basisopt.optimize O aug-cc-pvtz --add p:1 [--ham dcb] [--objective so|energy]
           [--targets valence|all|2p,3p] [--weights 1,4] [--point-nucleus]

adds the requested number of primitives per l to the (uncontracted) named set and optimises
their exponents (Nelder-Mead in log space, started from the geometric continuation).
Objective `so`: sum_i w_i (D_i/D_i^ref - 1)^2 with D_i = eps(n l j=l+1/2) - eps(n l j=l-1/2)
of the target shells and the reference the same set with the tight region of the optimised
l saturated (even-tempered, ratio 2).  The report compares base, geometric continuation,
optimised and saturated sets.

## contract.py, genbas.py

    from basisopt import contract, genbas
    ref = genbas.read(GENBAS, 'XE:PWCVQZ-SO')
    pattern = contract.pattern_from(ref)                # {l: (n contracted, [uncontracted])}
    prims = {l: list(e) for l, (e, c) in ref.shells.items()}
    new = contract.contract('Xe', prims, pattern, kind='so', name='PWCVQZ-SO')
    contract.compare(new, ref); genbas.append('GENBAS', new)

Recipe (the one of executables/basisGenerator.cpp and of CFOUR's xx2cbasis): atomic X2C-1e
HF in the primitives, occupied atomic orbitals = contracted functions, chosen primitives
appended uncontracted.
* kind='sf' : SF-X2C-1e HF.
* kind='so' / 'sog' / 'sob': X2C-1e HF + X2CAMF spin-orbit integrals of a 4c DC / DCG / DCB
  DHF; for l >= 1 the p1/2-type contractions come first, then the p3/2-type; the second
  line of the GENBAS entry is "nl  l n  l n ..." (contracted functions per kappa), which
  socutils.tools.basis_parser.parse_genbas(..., so_basis=True) reads.

What was reproduced (see ~/scr4/zmr_runs/basis_opt/STATUS.md for the numbers):
* XE:PWCVQZ-SO (closed shell): coefficients to 5e-9 with a point nucleus.
* BR:PVTZ-SO (open shell): 1e-4 (s) to 2e-3 (valence p) with aoc=True.
* O:PVTZ-X2C: NOT made with this recipe.  Its 1s, 2s contractions agree to 1e-6 with a
  SFX2C-1e ROHF of the 3P state (PySCF), and its 2p contraction is the average of the
  doubly and singly occupied ROHF 2p orbitals: a state-specific spherically averaged ROHF
  (CFOUR), not the configuration average.  The AOC recipe gives the same space to 1e-7
  and coefficients to 6e-3.
