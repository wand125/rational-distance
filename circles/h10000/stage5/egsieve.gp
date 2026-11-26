\\ egsieve.gp (mathematics-10, 2026-11-26): Mordell-Weil sieve on the quotient E_G of the vertex circle |P| = r
\\ (review 11/26, NOTE_review_1126.md 461862e2). Read after circles.gp and mwsieve2g.gp; it replaces mw_prime and
\\ mw_rpass and reuses mw_sieve, mw_img, mw_red, mw_tpass unchanged.
\\ With u = (1+t^2)/(1+t), A = r^2+2r+2, q(u) = (r+1)^2(r^2+1)u^2 - 4r(r+1)^2 u + 8r^2:
\\   f1 f2 f3 f4 = (1+t)^4 u (A u - 4r) q(u)   (f = [1+t^2, N2, N3, N4] of circles.gp; checked as an identity),
\\ so a four-distance point gives a rational point of E_G : W^2 = u (A u - 4r) q(u).
\\ Model: x = 1/u, Y = W/u^2: Y^2 = (A - 4r x) P(x), P(x) = 8r^2 x^2 - 4r(r+1)^2 x + (r+1)^2(r^2+1) = c3 x^3 + ...;
\\ X = c3 x, y = c3 Y: E : y^2 = X^3 + c2 X^2 + c1 c3 X + c0 c3^2, and u = c3 / X (O <-> u = 0, X = 0 <-> u = oo).
\\ t is a root of t^2 - u t + (1 - u) = 0; u = oo <-> t = -1 or t = oo. A class dies at l when no root t (mod l)
\\ passes the tests f1 f_j (j = 2,3,4) square or 0 mod l (mw_tpass). Unresolved cases pass.
EG_CTRL = 0;   \\ control mode: d0 != 0 replaces the tests by "d0 (u^2+4u-4) is a square or 0 mod l"
egm(r) = { my(A = r^2+2*r+2, P = 8*r^2*'x^2 - 4*r*(r+1)^2*'x + (r+1)^2*(r^2+1), g = (A - 4*r*'x)*P, c = Vec(g));
  if (#c != 4, error("deg")); [ellinit([0, c[2], 0, c[3]*c[1], c[4]*c[1]^2]), c[1]]; }
\\ S layout as mw_setup where mw_sieve reads it: S[9] gens on Em, S[10] torsion on Em, S[11] tests; S[15] = c3
eg_setup(r, ptsE, hi, satB = 100) =
{
  my(M = egm(r), E = M[1], ch, Em = ellminimalmodel(E, &ch), gens, R, tor, Tl, Q = cq(r));
  if (type(ch) == "t_INT", ch = [1, 0, 0, 0]);
  gens = vector(#ptsE, k, my(P = ptsE[k]); if (!ellisoncurve(E, P), error("point off E")); ellchangepoint(P, ch));
  for (k = 1, #gens, if (ellorder(Em, gens[k]) != 0, error("torsion point given")));
  if (#gens != hi, return([0, "count", [hi, #gens]]));
  R = ellrank(Em); if (R[2] != hi, return([0, "hi", [R[2], hi]]));
  if (#gens > 0 && matdet(ellheightmatrix(Em, gens)) <= 0, return([0, "dep"]));
  gens = if (#gens == 0, [], ellsaturation(Em, gens, satB));
  tor = elltors(Em); Tl = List([[0]]);
  if (tor[1] > 1, my(G = tor[3], Sz = tor[2]); Tl = List();
    if (#Sz == 1, for (a = 0, Sz[1]-1, listput(Tl, ellmul(Em, G[1], a))),
      for (a = 0, Sz[1]-1, for (b = 0, Sz[2]-1, listput(Tl, elladd(Em, ellmul(Em, G[1], a), ellmul(Em, G[2], b)))))));
  [1, r, "G", 0, 0, E, Em, ch, gens, Vec(Tl), Q[1..3], 0, #gens, 0, M[2]];
}
mw_prime(S, l) =
{
  my(E = S[6], Em = S[7], ch = S[8], c3 = S[15], tests = S[11]);
  if (Em.disc % l == 0, return(0));
  my(cs = concat([Vec(E[1..5]), ch, [c3, S[2]], concat([Vec(tests[k]) | k <- [1..#tests]])]));
  for (k = 1, #cs, if (valuation(denominator(cs[k]), l) > 0, return(0)));
  if (valuation(c3, l) != 0 || valuation(ch[1], l) != 0, return(0));
  my(El = ellinit(Em, l), g = [mw_red(P, l) | P <- S[9]], o = [ellorder(El, P) | P <- g], T = [mw_red(P, l) | P <- S[10]]);
  [l, El, g, o, T, Map()];
}
\\ pass test from u mod l ("inf" allowed)
eg_upass(S, ul, l) =
{
  if (EG_CTRL, return(if (ul === "inf", issquare(EG_CTRL * Mod(1, l)) || EG_CTRL % l == 0,
    my(v = EG_CTRL * (ul^2 + 4*ul - 4)); v == 0 || issquare(v))));
  my(tests = S[11]);
  if (ul === "inf", return(mw_tpass(tests, Mod(-1, l), l) || mw_tpass(tests, "inf", l)));
  my(D = ul^2 + 4*ul - 4, s);
  if (D != 0 && !issquare(D), return(0));
  s = if (D == 0, Mod(0, l), sqrt(D));
  mw_tpass(tests, (ul + s)/2, l) || mw_tpass(tests, (ul - s)/2, l);
}
mw_rpass(S, D, R) =
{
  my(l = D[1], key = if (R == [0], [0], lift(R)), v);
  if (mapisdefined(D[6], key, &v), return(v));
  if (R == [0], v = eg_upass(S, Mod(0, l), l),
    my(X = ellchangepointinv(R, S[8] * Mod(1, l)));
    v = if (X[1] == 0, eg_upass(S, "inf", l), eg_upass(S, S[15] * Mod(1, l) / X[1], l)));
  mapput(D[6], key, v); v;
}
\\ exact u of a rational point of Em
eg_u(S, P) = { if (P == [0], return(0)); my(X = ellchangepointinv(P, S[8])); if (X[1] == 0, "inf", S[15] / X[1]); }
\\ positive control: P0 = a combination of the generators (and torsion index ti); d0 = core of u0^2+4u0-4.
\\ The class of P0 satisfies the fake test at every l, so a sound sieve keeps a class.
eg_control(S, n, ti) =
{
  my(Em = S[7], P = S[10][ti]); for (i = 1, #n, P = elladd(Em, P, ellmul(Em, S[9][i], n[i])));
  my(u0 = eg_u(S, P)); if (u0 === "inf" || u0 == 0, return(0));
  my(w = u0^2 + 4*u0 - 4); core(numerator(w) * denominator(w));
}
\\ cross-check: for small classes, the exact u reduced mod l must give the same verdict as the class
eg_cross(S, PD, nb = 2) =
{
  my(k = #S[9], Em = S[7], nc = 0, nv = 0);
  forvec (n = vector(k, i, [-nb, nb]), for (ti = 1, #S[10],
    my(P = S[10][ti]); for (i = 1, k, P = elladd(Em, P, ellmul(Em, S[9][i], n[i])));
    my(u = eg_u(S, P));
    for (i = 1, #PD, my(D = PD[i], l = D[1], ul, dir);
      ul = if (u === "inf", "inf", if (valuation(denominator(u), l) > 0, "inf", u * Mod(1, l)));
      dir = eg_upass(S, ul, l);
      nc++; if (dir != mw_rpass(S, D, mw_img(D, n, ti)), nv++))));
  [nc, nv];
}
