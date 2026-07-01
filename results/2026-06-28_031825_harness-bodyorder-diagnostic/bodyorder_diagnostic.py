import sys; sys.path.insert(0, "src")
import numpy as np
from cuo_downfold.phase2_complete_basis import kbody_ops
def oprank(mats):
    if not mats: return 0
    return int(np.linalg.matrix_rank(np.array([M.ravel() for M in mats]), tol=1e-9))
print("N : cum-rank(<=1) <=2 <=3 <=4   | genuine-4body? (rank<=4 > rank<=3)")
for N in (3,4,5):
    ops=[]; r=[]
    for k in (1,2,3,4):
        ok = list(kbody_ops(N,k))
        ops += ok
        r.append(oprank(ops))
    g4 = r[3] > r[2]
    print(f"{N} : {r[0]:4d} {r[1]:4d} {r[2]:4d} {r[3]:4d}   | genuine 4-body present: {g4}  (Δ={r[3]-r[2]})")
