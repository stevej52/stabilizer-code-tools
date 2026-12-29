"""Engine checks: (1) float U against exact U (yz_bound) at sample points; (2) kmax at the six sizes of run_cases."""
import sys, os, time, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import engine as E, yz_bound as Y
rng = random.Random(3)
worst = 0.0
for (n, d) in [(12, 3), (20, 4), (31, 5), (45, 6), (60, 8)]:
    ch = E.Cheap(n, d); ctx = Y.Ctx(n, d, n, need_exact_B=False)
    for k in range(0, n - 1):
        for mode in ('A', 'XB', 'XL'):
            uf = ch.float_U(k, mode)
            P1, EZ, tl = Y.terms(ctx, k, mode); ue = float(Y.best_L_all(P1, EZ, tl)[0])
            if ue < 2 or uf < 2:
                rel = abs(uf - ue) / ue
                worst = max(worst, rel)
                assert rel < 1e-9, (n, d, k, mode, uf, ue)
print('float vs exact: max relative difference where U<2: %.2e' % worst)
t0 = time.time()
for (n, d) in [(121, 12), (122, 12), (125, 12), (169, 13), (170, 13), (171, 13)]:
    r = E.nd_kmax(n, d)
    print(r[:6], 'exact evals:', len(r[6]), '%.0fs' % (time.time() - t0))
