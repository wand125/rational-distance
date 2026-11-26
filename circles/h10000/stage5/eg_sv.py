# eg_sv.py (mathematics-10, 2026-11-26): E_G sieve for one circle from a line of eg_all.txt (5bc3e56c).
# usage: python eg_sv.py LINEFILE OUT DUMP PART NPART Lmax   (lines with lo=hi=#points only; others are skipped)
# out line: r type ok rank ntor res=[status,M,#primes,#surv] controls=n wrong=k cross=[checks,mismatches] ms=...
import sys, re, time, signal, cypari2
from cysignals.signals import AlarmInterrupt
p = cypari2.Pari(); p.allocatemem(400 * 10**6, silent=True); p.default("parisizemax", 3 * 10**9)
p('read("circles.gp")'); p('read("mwsieve2g.gp")'); p('read("egsieve.gp")')
IN, OUT, DUMP, PART, NPART, LMAX = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
f = open(OUT, 'a'); dmp = open(DUMP, 'a')
for i, l in enumerate(open(IN), 1):
    if i % NPART != PART: continue
    w = l.split(); r, typ = w[0], w[1]
    lo, hi = int(re.search(r' lo=(\d+)', l).group(1)), int(re.search(r' hi=(\d+)', l).group(1))
    pts = re.search(r' pts=(\[.*\]) u=', l).group(1)
    if lo != hi or pts.count('[') - 1 != hi: continue
    signal.alarm(3600); t = [time.time()]
    try:
        p('EG_CTRL = 0; S = eg_setup(%s, %s, %d)' % (r, pts, hi)); t.append(time.time())
        if p('S[1] == 0'):
            out = '%s %s skip %s' % (r, typ, str(p('S[2..#S]')).replace(' ', ''))
        else:
            p('PD = mw_primes(S, %d)' % LMAX); t.append(time.time())
            res = p('mw_sieve(S, PD)'); t.append(time.time())
            nctl = wrong = 0
            for n, ti in (('vector(#S[9], i, i == 1)', 1), ('vector(#S[9], i, 1)', 2)):
                if p('#S[9] == 0'): break
                d0 = p('eg_control(S, %s, %d)' % (n, ti))
                if d0 == 0: continue
                c = int(p('EG_CTRL = %s; my(rr = mw_sieve(S, PD)); EG_CTRL = 0; rr' % d0)[0]); nctl += 1; wrong += (c == 1)
            cross = p('eg_cross(S, PD, if (#S[9] <= 1, 4, if (#S[9] == 2, 2, 1)))') if int(res[0]) == 1 else '-'
            t.append(time.time())
            if int(res[0]) == 1:
                dmp.write('%s\t%s\t%s\t%s\t%s\n' % (r, str(p('Vec(S[7][1..5])')).replace(' ', ''), str(p('S[9]')).replace(' ', ''), p('#S[10]'), LMAX)); dmp.flush()
            out = '%s %s ok %s %s res=%s controls=%d wrong=%d cross=%s ms=%s' % (r, typ, p('#S[9]'), p('#S[10]'), str(res).replace(' ', ''),
                  nctl, wrong, str(cross).replace(' ', ''), ','.join(str(int(1000*(t[k+1]-t[k]))) for k in range(len(t)-1)))
    except AlarmInterrupt: out = '%s %s fail timeout3600' % (r, typ)
    except Exception as e: out = '%s %s fail %s' % (r, typ, str(e).replace(' ', '_')[:100])
    finally: signal.alarm(0)
    f.write(out + '\n'); f.flush()
f.write('DONE\n')
