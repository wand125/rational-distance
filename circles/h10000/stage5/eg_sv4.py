# eg_sv4.py (mathematics-10, 2026-11-27): eg_sv3.py with MW_CAP from the environment (EG_CAP, default 20000).
# eg_sv3.py: eg_sv2.py with the sieve restricted to the delta coset (egsieve_d.gp, eg_restrict);
# rank >= 3 is no longer deferred; the controls use offsets 1 and min(2, #offsets).
# (copied from eg_sv.py / eg_sv2.py, 2026-11-26: E_G sieve for one circle from a line of eg_all.txt (5bc3e56c).)
# (11/26 egsv2: parisizemax 1.5G; MW_CAP 20000 since the sieve lists live on the PARI heap; rank >= 3 deferred;
#  resumes after a crash, recording the circle in progress as failed)
# usage: python eg_sv.py LINEFILE OUT DUMP PART NPART Lmax   (lines with lo=hi=#points only; others are skipped)
# out line: r type ok rank ntor res=[status,M,#primes,#surv] controls=n wrong=k cross=[checks,mismatches] ms=...
import sys, re, time, signal, cypari2, os
from cysignals.signals import AlarmInterrupt
p = cypari2.Pari(); p.allocatemem(400 * 10**6, silent=True); p.default("parisizemax", 1500 * 10**6)
p('read("circles.gp")'); p('read("mwsieve2g.gp")'); p('read("egsieve.gp")'); p('read("egsieve_d.gp")'); p('MW_CAP = %d' % int(os.environ.get('EG_CAP', '20000')))
IN, OUT, DUMP, PART, NPART, LMAX = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
f = open(OUT, 'a'); dmp = open(DUMP, 'a')
done = set(x.split()[0] for x in open(OUT)) if os.path.exists(OUT) else set()
prog = OUT + '.prog'
if os.path.exists(prog):
    last = open(prog).read().split()
    if last and last[0] not in done: f.write('%s %s fail oom_or_kill\n' % (last[0], last[1])); f.flush(); done.add(last[0])
for i, l in enumerate(open(IN), 1):
    if i % NPART != PART: continue
    w = l.split(); r, typ = w[0], w[1]
    lo, hi = int(re.search(r' lo=(\d+)', l).group(1)), int(re.search(r' hi=(\d+)', l).group(1))
    pts = re.search(r' pts=(\[.*\]) u=', l).group(1)
    if lo != hi or pts.count('[') - 1 != hi: continue
    if r in done: continue
    open(prog, 'w').write('%s %s\n' % (r, typ))
    signal.alarm(900); t = [time.time()]
    try:
        p('EG_CTRL = 0; S = eg_setup(%s, %s, %d)' % (r, pts, hi)); t.append(time.time())
        if p('S[1] != 0'): p('S2 = eg_restrict(S)'); assert not p('S2 === 0'), 'restrict: torsion not Z/2'; p('S = S2'); t.append(time.time())
        if p('S[1] == 0'):
            out = '%s %s skip %s' % (r, typ, str(p('S[2..#S]')).replace(' ', ''))
        else:
            p('PD = mw_primes(S, %d)' % LMAX); t.append(time.time())
            res = p('mw_sieve(S, PD)'); t.append(time.time())
            nctl = wrong = 0
            for n, ti in (('vector(#S[9], i, i == 1)', 1), ('vector(#S[9], i, 1)', min(2, int(p('#S[10]'))))):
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
    except AlarmInterrupt: out = '%s %s fail timeout900' % (r, typ)
    except Exception as e: out = '%s %s fail %s' % (r, typ, str(e).replace(' ', '_')[:100])
    finally: signal.alarm(0)
    f.write(out + '\n'); f.flush()
f.write('DONE\n')
