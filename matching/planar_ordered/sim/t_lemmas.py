"""Tests of Lemmas 2.1, 3.1, 3.2, 3.3 and 7.1 of PROOF.md on random planar point sets (floats).
usage: t_lemmas.py sets seed"""
import sys, math, random, itertools
import networkx as nx
a, b0 = 17/20, 1/2
def potentials(P):
    n = len(P); D = [[math.dist(P[i], P[j]) for j in range(n)] for i in range(n)]
    r = [min(D[i][j] for j in range(n) if j != i) for i in range(n)]
    h = [min(D[i][j] - a*r[j] for j in range(n) if j != i) for i in range(n)]
    y = [min((a*r[i] + h[i])/2, (1 + b0)*r[i]/2) for i in range(n)]
    return D, r, h, y
def Phi(d, rho): return min(d/2, max((1 - b0)*d/2, (1 - a)*d/2 + a*rho/2))
def clusters(P, D, r, y):
    n = len(P); out = {}
    for T in itertools.combinations(range(n), 3):
        dint = sorted((D[T[0]][T[1]], D[T[0]][T[2]], D[T[1]][T[2]]))[1]
        Rout = {u: min(D[u][q] for q in range(n) if q not in T) for u in T}
        if dint < min(Rout.values()): out[T] = max(0.0, min(Phi(Rout[u], r[u]) - y[u] for u in T))
    return out
def run(nsets, seed):
    rnd = random.Random(seed); st = dict(sets=0, pairs=0, clusters=0, positive=0, matchings=0, v21=0, v31=0, v32=0, v33=0, least_slack_33=9.9)
    for _ in range(nsets):
        n = rnd.randint(5, 60); mode = rnd.random()
        if mode < 0.5: P = [(rnd.random(), rnd.random()) for _ in range(n)]
        else:                                                   # clumps, so that clusters are frequent
            P = []
            while len(P) < n:
                c = (rnd.random(), rnd.random()); e = rnd.choice((0.01, 0.03, 0.1))
                P += [(c[0] + e*rnd.gauss(0, 1), c[1] + e*rnd.gauss(0, 1)) for _ in range(rnd.choice((1, 2, 3, 3, 3)))]
            n = len(P)
        D, r, h, y = potentials(P); Z = clusters(P, D, r, y); st['sets'] += 1; st['clusters'] += len(Z); st['positive'] += sum(1 for v in Z.values() if v > 0)
        owner = {}
        for T in Z:
            for u in T:
                if u in owner: st['v31'] += 1
                owner[u] = T
        for u in range(n):
            if not ((1 - a)*r[u] - 1e-12 <= h[u] <= r[u] + 1e-12): st['v21'] += 1
            for q in range(u + 1, n):
                st['pairs'] += 1; d = D[u][q]
                if y[q] > min((1 + b0)*d/2, (1 + a)*d/2 - a*r[u]/2) + 1e-12 or y[u] > min((1 + b0)*d/2, (1 + a)*d/2 - a*r[q]/2) + 1e-12: st['v21'] += 1
                cut = sum(Z[T] for T in {owner.get(u), owner.get(q)} if T is not None and ((u in T) != (q in T)))
                if y[u] + y[q] + cut > d + 1e-12: st['v32'] += 1
        # Lemma 3.3: a subset X of at most 12 points, exact minimum matching, every choice of the free point
        k = rnd.randint(3, min(12, n)); c0 = rnd.randrange(n); X = sorted(range(n), key=lambda j: D[c0][j])[:k]
        frees = X if k % 2 else [None]
        for vs in frees:
            Y = [v for v in X if v != vs]; G = nx.Graph()
            for i in Y:
                for j in Y:
                    if i < j: G.add_edge(i, j, weight=-D[i][j])
            M = nx.max_weight_matching(G, maxcardinality=True); L = sum(D[i][j] for i, j in M)
            low = sum(y[v] for v in Y) + sum(z for T, z in Z.items() if all(u in X for u in T) and vs not in T)
            st['matchings'] += 1; st['least_slack_33'] = min(st['least_slack_33'], (L - low)/L)
            if L < low - 1e-12: st['v33'] += 1
    return st
def lemma71(ncases, seed):
    rnd = random.Random(seed); bad = 0; least = 9.9
    for _ in range(ncases):
        sg = 1 + rnd.random()**2*4; tau = rnd.random()**2*2; ph = rnd.uniform(math.acos(1/(2*sg)), math.pi)*rnd.choice((1, -1))
        Yz = min((1 + a)*sg/2 - a/2, (1 + b0)*sg/2); rx = max(sg, 1 + 2*tau, min((1 + 2*tau)/(1 - b0), (1 + 2*tau - a)/(1 - a)))
        nu = 2*(Yz + tau); rz = max(sg, nu, min(nu/(1 - b0), (nu - a*sg)/(1 - a)))
        T = [(0.0, 0.0), (1.0, 0.0), (sg*math.cos(ph), sg*math.sin(ph))]; rad = [rx, rx, rz]; P = list(T)
        for _ in range(rnd.randint(1, 12)):                     # outside points just outside one of the three closed discs
            i = rnd.randrange(3); t = rnd.uniform(0, 2*math.pi); R = rad[i]*(1 + rnd.choice((1e-9, 1e-4, 0.02, 0.3)))
            q = (T[i][0] + R*math.cos(t), T[i][1] + R*math.sin(t))
            if all(math.dist(q, T[j]) > rad[j] for j in range(3)): P.append(q)
        if len(P) == 3: continue
        D, r, h, y = potentials(P); Z = clusters(P, D, r, y)
        if (0, 1, 2) not in Z or Z[(0, 1, 2)] < tau - 1e-9: bad += 1
        else: least = min(least, Z[(0, 1, 2)] - tau)
    return bad, least
if __name__ == '__main__':
    n = int(sys.argv[1]); seed = int(sys.argv[2]); st = run(n, seed)
    print("random sets %(sets)d, pairs %(pairs)d, clusters %(clusters)d (z_T > 0: %(positive)d), matchings %(matchings)d" % st)
    print("violations: Lemma 2.1 %(v21)d, Lemma 3.1 %(v31)d, Lemma 3.2 %(v32)d, Lemma 3.3 %(v33)d; least (length - bound)/length in Lemma 3.3: %(least_slack_33).1e (equality occurs: two points that are nearest to each other)" % st)
    bad, least = lemma71(20*n, seed + 1)
    print("Lemma 7.1: %d cases, failures %d, least z_T - tau %.2e" % (20*n, bad, least))
