"""Tests for the fermionic ED engine AND the production clusters module.

Each test checks against an analytic result or an independent construction, so a
failure points at real physics, not an arbitrary fixture. The clusters cross-check
puts the (previously untested) production Hamiltonians under test by rebuilding one
of them from the audited `fermion.py` primitives and demanding agreement.

Runnable two ways: `pytest` (uses conftest.py for the path) or
`PYTHONPATH=src python tests/test_fermion.py` (uses the __main__ runner below).
"""
import numpy as np

from cuo_downfold import fermion
from cuo_downfold.models import clusters


def test_anticommutation_creation_annihilation():
    """{c_i, c_j^dagger} = delta_ij on a three-mode Fock space (validates JW signs)."""
    n_modes = 3
    identity = np.eye(1 << n_modes)
    for i in range(n_modes):
        for j in range(n_modes):
            ci = fermion.annihilation(i, n_modes)
            cjd = fermion.creation(j, n_modes)
            anti = (ci @ cjd + cjd @ ci).toarray()
            expected = identity if i == j else np.zeros_like(identity)
            np.testing.assert_allclose(anti, expected, atol=1e-12)


def test_single_site_hubbard_spectrum():
    """One site (two spin-orbitals), H = U n_up n_down -> spectrum {0,0,0,U}."""
    n_modes, U = 2, 7.0
    H = U * (fermion.number(0, n_modes) @ fermion.number(1, n_modes))
    evals = np.sort(np.linalg.eigvalsh(H.toarray()))
    np.testing.assert_allclose(evals, [0.0, 0.0, 0.0, U], atol=1e-12)


def test_two_site_hubbard_half_filling_ground_state():
    """Two-site Hubbard at half filling: E_0 = (U - sqrt(U^2 + 16 t^2)) / 2.

    Built from fermion primitives (no separate model module) and restricted to the
    two-particle sector, exercising hopping signs plus the sector machinery.
    """
    t, U = 1.0, 4.0
    n = 4  # modes: 0,1 = site0 up/dn ; 2,3 = site1 up/dn
    cre, ann, num = fermion.creation, fermion.annihilation, fermion.number
    H = U * (num(0, n) @ num(1, n) + num(2, n) @ num(3, n))
    for s in (0, 1):  # hop both spins, both directions
        H = H - t * (cre(s, n) @ ann(2 + s, n) + cre(2 + s, n) @ ann(s, n))
    H_sector = fermion.restrict(H, fermion.fixed_n_states(n, 2))
    e0 = np.linalg.eigvalsh(H_sector)[0]
    assert np.isclose(e0, (U - np.sqrt(U**2 + 16 * t**2)) / 2, atol=1e-10)


def _dl_hamiltonian_from_fermion(params, N):
    """Rebuild the d+L two-plaquette Hamiltonian from fermion.py primitives, sector N.

    Independent of clusters.py (different code path, same physics) so the two can be
    cross-checked. Mode order matches clusters._dl_idx: ((cell*2+orb)*2+spin).
    """
    n = 8
    cre, ann, num = fermion.creation, fermion.annihilation, fermion.number
    idx = lambda cell, orb, spin: ((cell * 2 + orb) * 2 + spin)
    ed, eL = params["ed"], params["eL"]
    tpd, tLL, tdL = params["tpd"], params["tLL"], params["tdL_inter"]
    Ud, UL, V = params["Ud"], params["UL"], params["VdL"]
    H = 0
    for cell in (0, 1):
        nd = num(idx(cell, 0, 0), n) + num(idx(cell, 0, 1), n)
        nL = num(idx(cell, 1, 0), n) + num(idx(cell, 1, 1), n)
        H = H + ed * nd + eL * nL + V * (nd @ nL)
        H = H + Ud * (num(idx(cell, 0, 0), n) @ num(idx(cell, 0, 1), n))
        H = H + UL * (num(idx(cell, 1, 0), n) @ num(idx(cell, 1, 1), n))

    def hop(p, q, amp):
        return amp * (cre(p, n) @ ann(q, n) + cre(q, n) @ ann(p, n))

    for cell in (0, 1):
        for sp in (0, 1):
            H = H + hop(idx(cell, 0, sp), idx(cell, 1, sp), -tpd)
    for sp in (0, 1):
        H = H + hop(idx(0, 1, sp), idx(1, 1, sp), -tLL)
        H = H + hop(idx(0, 0, sp), idx(1, 1, sp), -tdL)
        H = H + hop(idx(1, 0, sp), idx(0, 1, sp), -tdL)
    return fermion.restrict(H, fermion.fixed_n_states(n, N))


def test_clusters_match_fermion_engine():
    """Production clusters.py agrees with an independent fermion.py rebuild (d+L model).

    Spectra of every hole sector must agree to ~1e-12; this is the unit test the
    production Hamiltonian previously lacked.
    """
    params = dict(ed=0.0, eL=3.0, tpd=1.3, tLL=0.55, tdL_inter=0.35, Ud=8.0, UL=4.0, VdL=1.2)
    for N in (1, 2, 3, 4):
        H_clusters = np.asarray(clusters.build_cuo4_dl_two_plaquette(N, params)[0])
        H_fermion = _dl_hamiltonian_from_fermion(params, N)
        w_c = np.sort(np.linalg.eigvalsh(H_clusters))
        w_f = np.sort(np.linalg.eigvalsh(H_fermion))
        np.testing.assert_allclose(w_c, w_f, atol=1e-10)


def test_cu2o7_hermitian_and_conserves_number():
    """clusters.build_cu2o7 is Hermitian and lives entirely in its hole sector."""
    params = {"Delta": 3.0, "t_pd": 1.0, "t_pp": 0.3, "U_d": 8.0, "U_p": 4.0, "V_pd": 0.5}
    for N in (1, 2):
        H, basis = clusters.build_cu2o7(N, params)
        A = H.toarray()
        np.testing.assert_allclose(A, A.T, atol=1e-12)
        assert all(bin(s).count("1") == N for s in basis)  # number conservation


if __name__ == "__main__":
    tests = [v for k, v in sorted(globals().items()) if k.startswith("test_")]
    failed = 0
    for fn in tests:
        try:
            fn()
            print(f"PASS  {fn.__name__}")
        except Exception as exc:  # report rather than abort the whole run
            failed += 1
            print(f"FAIL  {fn.__name__}: {type(exc).__name__}: {exc}")
    print(f"\n{len(tests) - failed}/{len(tests)} passed")
    raise SystemExit(1 if failed else 0)
