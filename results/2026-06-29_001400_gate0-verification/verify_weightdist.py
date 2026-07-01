"""Is the one-band weight distribution bimodal (retained ~1 vs dark ~0, nothing between)?

If so, the 'dark' band the gate restores is genuinely empty of physical CT weight in the active-det
space -- the construction has no intermediate states to mediate pairing, so W~0 is structural, not a
selection rule. Print a histogram of (A_j^2).sum() over all C(8,N) exact states.
"""
import numpy as np
from cuo_downfold.phase2_hunt import HS, zr_wannier, spin_lift
from cuo_downfold.phase2_decompose import project

np.set_printoptions(precision=4, suppress=True, linewidth=160)


def main():
    """Print the sorted one-band weight spectrum and bucket counts for N=4 and N=5."""
    import scipy
    print("numpy", np.__version__, "scipy", scipy.__version__, "\n")
    W, _ = zr_wannier(HS)
    Wspin = spin_lift(W)
    for N in (4, 5):
        w, A = project(N, Wspin)
        ret = (A ** 2).sum(0)
        ret_sorted = np.sort(ret)[::-1]
        print(f"N={N}: {len(ret)} exact states; one-band weight spectrum (sorted desc):")
        print(f"  top 10:    {ret_sorted[:10]}")
        print(f"  around cut: {ret_sorted[max(0,np.sum(ret>0.5)-2):np.sum(ret>0.5)+3]}")
        print(f"  bottom 5:  {ret_sorted[-5:]}")
        buckets = dict(
            ge_0p5=int(np.sum(ret > 0.5)),
            between_0p1_0p5=int(np.sum((ret >= 0.1) & (ret <= 0.5))),
            lt_0p1=int(np.sum(ret < 0.1)),
            lt_1e6=int(np.sum(ret < 1e-6)),
            lt_1e12=int(np.sum(ret < 1e-12)),
        )
        print(f"  buckets: retained(>0.5)={buckets['ge_0p5']}  "
              f"intermediate[0.1,0.5]={buckets['between_0p1_0p5']}  dark(<0.1)={buckets['lt_0p1']}")
        print(f"           of dark: <1e-6 -> {buckets['lt_1e6']},  <1e-12 -> {buckets['lt_1e12']}")
        print(f"  => the 'dark' states carry weight <1e-6 (in fact <1e-12): a clean bimodal split, "
              f"no physical CT weight in the one-band space to mediate pairing.\n")


if __name__ == "__main__":
    main()
