# Stage 5: Mordell–Weil sieve on E_G (height 10000)

The quotient by the diagonal symmetry t ↦ (1−t)/(1+t): with u = (1+t²)/(1+t), A = r²+2r+2 and
q(u) = (r+1)²(r²+1)u² − 4r(r+1)²u + 8r², f1 f2 f3 f4 = (1+t)⁴ · u(Au − 4r)q(u), so a four-distance point gives a
rational point of E_G : W² = u(Au − 4r)q(u). See docs/h10000.html (stage 5) and the two caveats at its top.

| File | Contents |
|---|---|
| `eg_rank_all.gp`, `eg_run.py` | ellrank on E_G for the 3,818 circles left after stage 4 (PARI 2.17.2 via cypari2) |
| `eg_rank_all.txt` | its output: `r type lo= hi= rootno= N= tors= ms= E= pts= u=` (3,818 lines) |
| `egsieve.gp` | the sieve on E_G; read after `../../circles.gp` and `mwsieve2g.gp` |
| `mwsieve2g.gp` | the Mordell–Weil sieve of stages 3–4 (`mw_sieve` and helpers) |
| `eg_sv.py`, `eg_sv2.py` | drivers (first run; rerun of the remaining circles with a cap on the candidate lists and rank ≥ 3 left out) |
| `closed_eg.txt` | the 1,590 excluded circles: `r type ok rank ntors res=[1,M,#primes,0] controls=2 wrong=0 cross=[checks,0] ms=...` |
| `closed_eg_generators.txt` | for each, the curve `[a1..a5]` on which the sieve ran, the saturated generators, #torsion and Lmax (tab-separated) |
| `egsieve_d.gp` | the sieve restricted to the 2-descent coset (`eg_restrict`), with only the primes l for which #E_G(F_l) is 100-smooth; read after `egsieve.gp` |
| `eg_sv3.py`, `eg_sv4.py` | drivers for the coset sieve on the 76 circles left by the first run (`eg_sv4.py` takes the cap on the candidate lists from `EG_CAP`) |
| `closed_eg_coset.txt` | the 62 circles excluded by the coset sieve, in the format of `closed_eg.txt` |
| `closed_eg_coset_generators.txt` | for each, the curve, generators, #torsion and Lmax, as in `closed_eg_generators.txt` |

Run from a directory that holds `circles.gp`, `mwsieve2g.gp` and `egsieve.gp`:
`python eg_sv2.py LINEFILE OUT DUMP PART NPART 20000`, where LINEFILE has lines of `eg_rank_all.txt`.

---

# 段 5：E_G の上の Mordell–Weil ふるい（高さ 10000）

対角線の対称 t ↦ (1−t)/(1+t) による商。u = (1+t²)/(1+t)、A = r²+2r+2、q(u) = (r+1)²(r²+1)u² − 4r(r+1)²u + 8r² とおくと
f1 f2 f3 f4 = (1+t)⁴ · u(Au − 4r)q(u) なので、4 距離点から E_G : W² = u(Au − 4r)q(u) の有理点が得られる。
説明は docs/h10000.html の段 5、前提はその冒頭の 2 つの但し書き。

ファイルは上の表のとおり。`closed_eg.txt` は除外した 1,590 円（対照の誤り 0、照合の食い違い 0）、
`closed_eg_generators.txt` はふるいに使った曲線・飽和した生成元・torsion の数・Lmax。
`egsieve_d.gp` は 2 降下の剰余類に限ったふるい（`eg_restrict`）で、#E_G(F_l) が 100 までの素数だけで割れる素数 l だけを使う。
`eg_sv3.py`・`eg_sv4.py` は最初の走で残った 76 円にかけた駆動部、`closed_eg_coset.txt` はそれで除外した 62 円（対照の誤り 0、照合の食い違い 0）、
`closed_eg_coset_generators.txt` はその曲線・生成元・torsion の数・Lmax。
