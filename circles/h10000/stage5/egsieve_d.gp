\\ egsieve_d.gp (mathematics-10, 2026-11-27): restrict the E_G sieve to the coset of the 2-isogeny descent map.
\\ Read after circles.gp, mwsieve2g.gp, egsieve.gp. From review 11/27 (NOTE_review_1127.md e7484847):
\\ F1 F4 = u(Au-4r)(1+t)^2, so at a four-distance point u(Au-4r) = (A - 4r x)/x^2 is a nonzero square (x = 1/u).
\\ On Em, delta(P) = class of (X(P) - e) (e = X of the 2-torsion point T; delta(T) = f'(e)) is a homomorphism
\\ E(Q) -> Q*/Q*^2, and A - 4r x differs from X - e by a constant square class. So every four-distance point has
\\ delta(P) = delta(P0) for P0 the point with u0 = 2r/(r+1) (s = r on Gamma_r: u0(Au0-4r) = (r u0)^2).
\\ The points P = sum n_i g_i + eps T with delta(P) = delta(P0) are offsets sum a_i g_i + eps T (a in F_2^k solving the
\\ linear condition) plus the lattice of 2 g_i: eg_restrict returns S with S[9] = [2 g_i], S[10] = those offsets.
\\ O and T (u = 0, oo) are kept when they solve the condition; the sieve treats them as before.
eg_cls(x) = { if (x == 0, error("delta of a 2-torsion x")); core(numerator(x) * denominator(x)); }
eg_delta(Em, e, P) = { if (P == [0], return(1)); if (P[1] == e, my(f = 4*'x^3 + Em.b2*'x^2 + 2*Em.b4*'x + Em.b6); return(eg_cls(subst(deriv(f), 'x, e)))); eg_cls(P[1] - e); }
eg_P0(S) =
{
  my(r = S[2], u0 = 2*r/(r+1), X0 = S[15] / u0, E = S[6], y);
  \\ E: y^2 = X^3 + a2 X^2 + a4 X + a6
  my(f = X0^3 + E.a2*X0^2 + E.a4*X0 + E.a6); if (!issquare(f, &y), error("P0 not on E"));
  ellchangepoint([X0, y], S[8]);
}
eg_restrict(S) =
{
  my(Em = S[7], g = S[9], k = #g, Tl = S[10]);
  if (#Tl != 2, return(0));
  my(T = Tl[2], e = T[1], P0 = eg_P0(S), d0 = eg_delta(Em, e, P0), ds = concat([eg_delta(Em, e, P) | P <- g], [eg_delta(Em, e, T)]), off = List());
  if (!ellisoncurve(Em, P0), error("P0 off Em"));
  if (d0 != 2, error("d0 != 2"));   \\ review 11/27: X - e = 8r^2 (A - 4r x), so delta = class of 2(A - 4r x) = 2 at P0 (A - 4r x0 = r^2)
  forvec (a = vector(k + 1, i, [0, 1]),
    my(c = 1); for (i = 1, k + 1, if (a[i], c = core(c * ds[i])));
    if (c == d0, my(P = if (a[k+1], T, [0])); for (i = 1, k, if (a[i], P = elladd(Em, P, g[i]))); listput(off, P)));
  my(S2 = S); S2[9] = [ellmul(Em, P, 2) | P <- g]; S2[10] = Vec(off); S2;
}
\\ saturation only to EG_SMOOTH (ellsaturation(., 100)): the index m of <g, T> in E(Q) may have prime factors > 100.
\\ If gcd(m, #E(F_l)) = 1, the image of E(Q) in E(F_l) equals the image of <g, T>; so use only l with #E(F_l)
\\ EG_SMOOTH-smooth (review 11/27, REVIEW_egsieve_d_1127.md 943e662b). This removes the saturation caveat for the sieve.
EG_SMOOTH = 100;
eg_mw_prime0 = mw_prime;
mw_prime(S, l) = { my(D = eg_mw_prime0(S, l)); if (D == 0, return(0)); my(n = ellcard(D[2])); if (n > 1 && vecmax(factor(n)[,1]) > EG_SMOOTH, return(0)); D; }
\\ control without core(): with S[9] = 2 g_i the control point is large and core() would factor a huge number.
\\ d0 = num * den of u0^2 + 4u0 - 4 differs from its core by a square, so the control point still satisfies
\\ "d0 (u^2+4u-4) is a square" exactly; at l dividing that square the test passes (weaker, still a true positive).
eg_control(S, n, ti) =
{
  my(Em = S[7], P = S[10][ti]); for (i = 1, #n, P = elladd(Em, P, ellmul(Em, S[9][i], n[i])));
  my(u0 = eg_u(S, P)); if (u0 === "inf" || u0 == 0, return(0));
  my(w = u0^2 + 4*u0 - 4); if (w == 0, return(0)); numerator(w) * denominator(w);
}
