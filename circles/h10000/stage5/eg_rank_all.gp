\\ 11/26 mathematics-10: E_G (review 11/26, NOTE 461862e2) ellrank on all open circles
\\ model: x=1/u, Y=W/u^2, Y^2=(A-4r x)P(x); X=c3 x, y=c3 Y: y^2=X^3+c2 X^2+c1 c3 X+c0 c3^2 ; u=c3/X
\\ usage: IN=.. OUT=.. PART=k NPART=m gp -q eg_rank_all.gp   (lines i with i%NPART==PART)
egm(r)={my(A=r^2+2*r+2,P=8*r^2*x^2-4*r*(r+1)^2*x+(r+1)^2*(r^2+1),g=(A-4*r*x)*P,c=Vec(g));
 if(#c!=4,error("deg"));my(c3=c[1],c2=c[2],c1=c[3],c0=c[4]); [ellinit([0,c2,0,c1*c3,c0*c3^2]),c3]};
one(s)={my(w=strsplit(s," "),r=eval(w[1]),t0=getabstime(),M,E,Em,ch,R,pts,us,rn,N);
  M=egm(r);E=M[1];Em=ellminimalmodel(E,&ch);R=ellrank(Em,4);
  pts=vector(#R[4],k,ellchangepointinv(R[4][k],ch));
  us=vector(#pts,k,if(#pts[k]==1,"inf",M[2]/pts[k][1]));
  rn=ellrootno(Em);N=ellglobalred(Em)[1];
  Str(w[1]," ",w[2]," lo=",R[1]," hi=",R[2]," rootno=",rn," N=",N," tors=",elltors(Em)[2]," ms=",getabstime()-t0," E=",E[1..5]," pts=",pts," u=",us)};
IN=getenv("IN");OUT=getenv("OUT");PART=eval(getenv("PART"));NPART=eval(getenv("NPART"));L=readstr(IN);
{for(i=1,#L, if(i%NPART!=PART,next); write(OUT,one(L[i])))}
write(OUT,"DONE");
quit;
