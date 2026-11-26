# eg_run.py (mathematics-10, 2026-11-26): E_G ellrank on open circles via cypari2 (same functions as eg_rank_all.gp).
# usage: python eg_run.py IN OUT PART NPART   (lines i, 1-based, with i%NPART==PART); 900 s per circle via SIGALRM
import sys, signal, cypari2
from cysignals.signals import AlarmInterrupt
p = cypari2.Pari(); p.allocatemem(2*10**9, silent=True)
IN, OUT, PART, NPART = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
p('egm(r)=my(A=r^2+2*r+2,P=8*r^2*x^2-4*r*(r+1)^2*x+(r+1)^2*(r^2+1),g=(A-4*r*x)*P,c=Vec(g));if(#c!=4,error("deg"));[ellinit([0,c[2],0,c[3]*c[1],c[4]*c[1]^2]),c[1]]')
p('one(s)=my(w=strsplit(s," "),r=eval(w[1]),t0=getabstime(),M,E,Em,ch,R,pts,us,rn,N);M=egm(r);E=M[1];Em=ellminimalmodel(E,&ch);R=ellrank(Em,4);pts=vector(#R[4],k,ellchangepointinv(R[4][k],ch));us=vector(#pts,k,if(#pts[k]==1,"inf",M[2]/pts[k][1]));rn=ellrootno(Em);N=ellglobalred(Em)[1];Str(w[1]," ",w[2]," lo=",R[1]," hi=",R[2]," rootno=",rn," N=",N," tors=",elltors(Em)[2]," ms=",getabstime()-t0," E=",E[1..5]," pts=",pts," u=",us)')
lines = [l.strip() for l in open(IN) if l.strip()]
with open(OUT, 'a') as f:
    for i, l in enumerate(lines, 1):
        if i % NPART != PART: continue
        signal.alarm(900)
        try: s = str(p('one("%s")' % l))
        except AlarmInterrupt: s = l + ' fail timeout900'
        except Exception as e: s = l + ' fail ' + str(e).replace(' ', '_')[:80]
        finally: signal.alarm(0)
        f.write(s + '\n'); f.flush()
    f.write('DONE\n')
