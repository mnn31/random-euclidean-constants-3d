"""Test of the bound of a whole box in rej3h.c (float, not a proof). For random blocks, frames and boxes the program's
bound of a class (the sum over sub-boxes, before the factor 2 K2) is compared with a Monte Carlo value of the integral it
bounds: over a in the block and zeta in the box, of rho g1 L^3 1{g(c') > g(c)} (sum over the rows of the class of
1{row} Pi) r^2 sin th, with exact volumes. The bound must not be below the integral (up to the Monte Carlo error).
The row of four balls (class E3 in frame 3) is left out.
  python3 boxint.py patch rej3h.c probe.c           writes the probe program (prints the bound for the boxes of PROBE_FILE)
  python3 boxint.py make NB seed n [lo hi] > boxes.txt      (box sizes 10^lo to 10^hi, default -2.3 -0.7)
  python3 boxint.py cmp NB boxes.txt probe.out seed N      (N points per box)"""
import sys, math
import numpy as np
sys.path.insert(0, sys.path[0] + '/..')
NT = 16384
if sys.argv[1] == 'patch':
    s = open(sys.argv[2]).read()
    a = '    act_init(); if(getenv("REJ_NOT")) USET=0;\n'
    b = a + """    typedef struct { int id,fr,bx,br,kt0,kt1,kp0,kp1; double r0,sr; } Pr; Pr*PR=malloc(2000000*sizeof(Pr)); int NPR=0;
    { FILE*pf=fopen(getenv("PROBE_FILE"),"r"); Pr p;
      while(pf && NPR<2000000 && fscanf(pf,"%d %d %d %d %lf %lf %d %d %d %d",&p.id,&p.fr,&p.bx,&p.br,&p.r0,&p.sr,&p.kt0,&p.kt1,&p.kp0,&p.kp1)==10) PR[NPR++]=p; }
"""
    assert s.count(a) == 1; s = s.replace(a, b)
    a = "        double tot[3]={0,0,0};\n"
    b = """        for(int pi=0;pi<NPR;pi++) if(PR[pi].bx==BX[i] && PR[pi].br==BR[i]){ Pr p=PR[pi]; Ctx X; X.c=&c; X.fr=p.fr; X.nb=0; X.ns=0;
            const Frame*f=&c.F[p.fr]; double r0=p.r0, sr=p.sr; int kt0=p.kt0,kt1=p.kt1,kp0=p.kp0,kp1=p.kp1;
            I rp,ct,st,cp; boxiv(r0,sr,kt0,kt1,kp0,kp1,&rp,&ct,&st,&cp); int ktc=(kt0+kt1)/2, kpc=(kp0+kp1)/2;
            double Om=Omega(f->tab,gunit(rp.hi,CT[kt0],ST[kt0]));
            double dth=up_div(up_mul(up_mul(IPI.hi,2.0),(double)(kt1-kt0)),3.0*NT), dph=up_div(up_mul(IPI.hi,(double)(kp1-kp0)),(double)NT);
            double eps=up_add(up_mul(dth,0.5),up_mul(up_mul(ST[ktc].hi,dph),0.5));
            double T[6]={0,0,0,0,0,0}, Ph[3]={0,0,0}, Mw[2*NR]; memset(Mw,0,sizeof Mw); Fl F; Rows R;
            if(Om>0){ flags(&c,p.fr,rp,ct,st,cp,&F); rowvals(&c,p.fr,rp,ct,st,cp,rp.lo,CT[ktc],ST[ktc],CP[kpc],eps,sr,7,&F,&R,T,1);
                if(p.fr==3) R.on[6]=0;
                sub(&X,&R,r0,sr,r0,sr,kt0,kt1,kp0,kp1,SUBD,&F,Om,Ph,Mw); }
            #pragma omp critical
            printf("PROBE %d %.17g %.17g %.17g\\n",p.id,Ph[0],Ph[1],Ph[2]); }
        if(NPR){ r[0]=r[1]=r[2]=0; continue; }
        double tot[3]={0,0,0};
"""
    assert s.count(a) == 1; s = s.replace(a, b); open(sys.argv[3], 'w').write(s); sys.exit()
from vol import lens3, union3, smt3, pw, pwc, OM
NB = int(sys.argv[2]); LO, HI = (float(sys.argv[5]), float(sys.argv[6])) if sys.argv[1] == "make" and len(sys.argv) > 6 else (-2.3, -0.7)
if sys.argv[1] == 'make':
    rng = np.random.default_rng(int(sys.argv[3])); n = int(sys.argv[4]); i = 0
    while i < n:
        bx = int(rng.integers(NB // 4, NB)); br = int(rng.integers(1, NB)); x = (bx + 0.5) / NB - 0.5; rho = (br + 0.5) / NB; t = math.hypot(x, rho)
        if not (t < 0.97 and t > 0.1 and x > -t / 2 + 0.04 and x < t * t / 2 - 0.04): continue
        fr = int(rng.integers(0, 4)); L = t if fr < 2 else 1.0; size = 10 ** rng.uniform(LO, HI)
        rr = rng.uniform(0.05, 2.2) / L; sr = size * rng.uniform(0.5, 1) / L
        wt = max(4, int(size * NT * rng.uniform(0.5, 1) / max(L * rr, 0.2) / 2)); wp = max(4, int(size * NT * rng.uniform(0.5, 1) / max(L * rr, 0.2)))
        wt = min(wt, NT // 4); wp = min(wp, NT // 2)
        kt0 = int(rng.integers(0, NT - wt)); kp0 = int(rng.integers(0, NT - wp))
        print(i, fr, bx, br, '%.17g %.17g' % (rr, sr), kt0, kt0 + wt, kp0, kp0 + wp); i += 1
    sys.exit()
P = {}
for l in open(sys.argv[4]):
    f = l.split(); P[int(f[1])] = np.array([float(u) for u in f[2:5]])
rng = np.random.default_rng(int(sys.argv[5])); N = int(sys.argv[6])
ratios = []; bad = 0; nz = 0; tb = [0.0, 0.0]
for l in open(sys.argv[3]):
    f = l.split(); i = int(f[0])
    if i not in P: continue
    fr, bx, br = int(f[1]), int(f[2]), int(f[3]); r0, sr = float(f[4]), float(f[5]); kt0, kt1, kp0, kp1 = map(int, f[6:10])
    x = (bx + rng.random(N)) / NB - 0.5; rho = (br + rng.random(N)) / NB; t = np.hypot(x, rho)
    g1 = t + 1 - np.sqrt(t * t - x + 1 + math.sqrt(3) * rho); ok = (t < 1) & (x > -t / 2) & (x <= t * t / 2) & (g1 > 0)
    r_ = r0 + sr * rng.random(N); tha, thb = 2 * math.pi / 3 * kt0 / NT, 2 * math.pi / 3 * kt1 / NT; pha, phb = math.pi * kp0 / NT, math.pi * kp1 / NT
    th = tha + (thb - tha) * rng.random(N); ph = pha + (phb - pha) * rng.random(N)
    m = N; v = np.zeros((m, 3)); a = np.stack([x, rho, np.zeros(m)], 1); b = np.zeros((m, 3)); b[:, 0] = 1; one = np.ones(m)
    q, p, o = ((v, a, b), (a, v, b), (v, b, a), (b, v, a))[fr]
    L = np.linalg.norm(p - q, axis=1); e = (p - q) / L[:, None]; f1 = (o - q) - ((o - q) * e).sum(1)[:, None] * e; f1 /= np.linalg.norm(f1, axis=1)[:, None]
    if fr < 2: f1 = -f1
    e3 = np.zeros((m, 3)); e3[:, 2] = 1
    z = q + (L * r_)[:, None] * (np.cos(th)[:, None] * e + (np.sin(th) * np.cos(ph))[:, None] * f1 + (np.sin(th) * np.sin(ph))[:, None] * e3)
    r = L * r_; dv = np.linalg.norm(z, axis=1); da = np.linalg.norm(z - a, axis=1); db = np.linalg.norm(z - b, axis=1)
    dp = np.linalg.norm(z - p, axis=1); do = np.linalg.norm(z - o, axis=1)
    conf = ok & (L + r - smt3(q, p, z) > g1); IN = (dp >= r) & (do >= r)
    out1 = (da >= t) & (db >= 1); out2 = (dv >= t) & (db >= 1); out3 = (dv >= 1) & (da >= 1)
    w = rho * g1 * L ** 3 * r_ ** 2 * np.sin(th) * (sr * (thb - tha) * (phb - pha) / NB ** 2 / N)
    val = np.zeros(3); XZ = (11 / 16) * OM * r ** 3
    def acc(j, mk, dens): val[j] += (w[mk] * dens).sum()
    mk = conf & out1 & IN
    if mk.any(): acc(0, mk, pw(union3(a[mk], t[mk], b[mk], one[mk], z[mk], r[mk])))
    if fr in (0, 2):
        mk = conf & out1 & (r < t)
        if mk.any(): W = union3(a[mk], t[mk], b[mk], one[mk], v[mk], r[mk]); acc(0, mk, np.where(IN[mk], pwc(W, XZ[mk]), pw(W)))
    if fr in (0, 1):
        mk = conf & out1 & (r > t) & (r < 1) & (dp >= r)
        if mk.any(): W = union3(v[mk], r[mk], a[mk], r[mk], b[mk], one[mk]); acc(0, mk, np.where(do[mk] >= r[mk], pwc(W, XZ[mk]), pw(W)))
    mk = conf & out2 & IN
    if mk.any():
        V2 = OM * (t[mk] ** 3 + 1) - lens3(t[mk], one[mk], one[mk]); XN = union3(v[mk], t[mk], b[mk], one[mk], a[mk], t[mk]) - V2
        W = union3(v[mk], t[mk], b[mk], one[mk], z[mk], r[mk]); acc(1, mk, np.where(da[mk] < t[mk], pw(W), pwc(W, XN)))
    if fr == 1:
        mk = conf & out2 & (r < t)
        if mk.any(): W = union3(v[mk], t[mk], b[mk], one[mk], a[mk], r[mk]); acc(1, mk, np.where(IN[mk], pwc(W, XZ[mk]), pw(W)))
    if fr in (0, 1):
        mk = conf & out3 & IN
        if mk.any():
            V3 = 2 * OM - lens3(one[mk], one[mk], t[mk]); XN = union3(v[mk], one[mk], a[mk], one[mk], b[mk], one[mk]) - V3
            W = union3(v[mk], one[mk], a[mk], one[mk], z[mk], r[mk]); acc(2, mk, np.where(db[mk] < 1, pw(W), pwc(W, XN)))
    for j in range(3):
        if val[j] > 0:
            nz += 1; rt = P[i][j] / val[j]; ratios.append(rt); tb[0] += P[i][j]; tb[1] += val[j]
            if rt < 0.9:
                bad += 1
                if bad <= 6: print('LOW: box %d frame %d block %d %d class %d bound %.6g integral %.6g ratio %.4f' % (i, fr, bx, br, j + 1, P[i][j], val[j], rt))
u = np.array(ratios)
print('%d boxes, %d positive class integrals; bound/integral: min %.4f, 1%% quantile %.4f, median %.4f; below 0.9: %d' % (len(P), nz, u.min(), np.quantile(u, 0.01), np.median(u), bad))
print("sum of these bounds / sum of these integrals: %.4f" % (tb[0] / tb[1]))
