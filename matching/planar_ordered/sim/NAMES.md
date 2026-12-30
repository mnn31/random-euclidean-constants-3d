# Names in the programs of this folder

The programs were written from a working text with other names. They are floats only and prove nothing.

| in the programs | in PROOF.md |
|---|---|
| x, y, z of a cluster | u1, u2, z (section 7A.1) |
| s, s' (s2 in the code) | sl, sl' |
| c_u(q) | rm_u(q) |
| Ybar | ybar_T |
| zeta^s, "rooms 1.1", slack 1 | the charge of section 7A.1 with sl in the place of sl' (a smaller charge; not used in the text) |
| zeta^f, "rooms 1.6", "finer rooms", variant f, slack 2 | zeta_T of section 7A.1 |
| slack 0, zeta, z0 | the charge of section 7A.1 with sl = sl' = 0 |
| Lemma S1 | Lemmas 7A.1 and 7A.2 for the charge with one slack |
| Lemma S4, S5 | Lemma 7A.1, Lemma 7A.2 |
| Lemma S2, S6 | Lemma 7A.3 |
| (a), (U5) | (P3) |
| Y'_0, Y''_0, Yp0; c_0, c_1 | Yc_0; nu_0, nu_1 |
| U, D, W | Lambda, Delta_tau, Theta_tau |
| A, E, S | Vh, V3, the area of B(q, rho_q) outside Lambda and Delta_tau |
| Lemma S3, Z3 | Lemma 7A.4 |
| Z4, (i), (ii) | Lemma 7A.5 |
| Theorem O, Lemma O2, (iii) | Theorem 7B.1, Lemma 7B.4 |
| omega | the exact area of the proof of Lemma 7B.4 (the disc minus Lambda, Delta_tau and the places of a lower level) |
| omega-, iii_minus | So, and (iii) with So |
| lam | v Vh |
| In geoord.py and the tests of section 9A: Y, c, s, R, t | Yc_u, nu_u, s_u, Ro_u, t_u(q) |
| om, omega-; A; W; Q2 (pointphi.py); Phi | So; Vh; Theta_tau; Q3; the value of Sz for the bound (iii) alone |
| Psi_u, Psi-, Psi+; l_u, n_u (ps) | Ps_u, Ps-, Ps+; Lp_u, Np_u |
| lam (lambda_j), ww (w_j), e1, m2, Dl (Delta), E, M_v | chi_j, w_j, ee, mm, spr, Ec, Mv (Lemma 9A.3a) |
| w_low, w_high (wl, wh); Abar+; Qbar_j; m_b | So_low, So_high; Ah_b; X3_b(j); wt_b |
| e_u (third term of t_u) | lw_u |
| Lemma J; Lemma V; sub-nodes; (MV); Lemma D, D' | the Jensen step of Lemma 9A.1 with Lemma 9A.5b; Lemma 9A.1a; Lemma 9A.1b; Lemma 9A.3; Lemmas 9A.2, 9A.2a |
| the variable s (t_svar.py) | sq = sigma^2/2 |
| the options nat, naive, B and "state B" of s1chk.py | rules for mutual pairs; not used in this text |

Calls behind section 11:

    python3 s1chk.py pairs 2 3000 20 f            every pair, charge of 7A.1 with the prices of Lemma 7A.2
    python3 s1chk.py match 2 24 1500 f            against the shortest matching
    python3 s1chk.py pairs 2 3000 4 nohalf        the wrong variants: nohalf, noraise0, fine, fswap
    gcc -O2 -fopenmp -o ordchk ordchk.c -lm
    ./ordchk sigma phi tau lam slack samples grid seed
    python3 toyO.py

Calls behind cross-check 12 (the rule of section 9A):

    python3 t_mvform.py 1 200000                  the formula Mv on its extremal function, and nine wrong forms
    python3 t_gl.py 61 60 0.03 any                Mv against a Gauss rule (also 0.01; any, near1, kink, c0neg)
    python3 t_ord.py grad 11 2000 any             derivatives at points (any, near1, smalltau, kink, c0neg, big)
    python3 t_ord.py encl 21 700 0.1 any          enclosures and cell bounds (widths 0.3, 0.1, 0.03, 0.01; also edge)
    python3 t_ord.py encl 31 300 0.1 any hull     a fault put in on purpose (hull, dY, psi, delta)
    python3 t_pair.py 51 400 0.1 any              covers pair by pair, and the arcs Ps-, Ps_u, Ps+
    python3 outer.py 1 3000                       Lemma 9A.5a (seeds 1, 2, 3)
    python3 t_svar.py 41 300 0.1 any              the variable sigma^2/2
    python3 t_lemV.py 71 1500                     Lemmas 9A.1a and 9A.1b on random mixtures
    python3 wholebox.py 1.30 1.32 2.00 2.02 0.20 0.21 0.02 4 3 240        a whole box against direct integration
| In tarc.c, tcell.c (built on program 1): Phi, Psi_u; inv, "complemented cover"; rho, t_u | Fr_q, Ps_u; the cover that stands for the outside of disc q (Lemma 9A.4a); rho_q, t_u(q) |
| In tcut.c, ttilt.c, tform.c, tsmall.c (built on program 2): omega-, W; wclo, wchi, wlow, whigh; lam, w, a_k, b_k; ah, rh, hd, hm, hr; out, rm1; lens_up | So, Theta_tau; c_lo, c_hi, So_low, So_high; the numbers of Lemmas 9B.2, 9B.3, 9B.5; l_k, rad_k, Hd_k, Hm_kj, Hr_kj; out, rm1 of 9B.2; the bound of Lemma 9B.6 |
