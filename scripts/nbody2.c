/* Restricted 3-body stability. stdin: id Pb eb m_host m_other Pp cos_im w_b phase_p phase_b node e_p w_p ; argv[1]=N binary orbits, argv[2]=tolerance
   nbody.c with an eccentric planet start (phase_p = mean anomaly, w_p = argument of periastron). Identical to nbody.c for e_p=0, w_p=0, tolerance 1e-8.
   Frame centred on host; the binary stays on a fixed Kepler orbit; planet = test particle; Dormand-Prince 5(4).
   Fails if r > 2 a_b(1+e_b) or r < 0.01 au, or the planet comes within 0.01 au of the companion. Output: id survived(0/1) t_end/Pb */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#define TP 6.283185307179586
static double mh,mo,n,a,e,M0,cw,sw,sq; static const double G=2.959122082855911e-4;
static double Elast;
static void comp(double t,double*x){ double M=fmod(n*t+M0,TP),E=M+e*sin(M)+0.5*e*e*sin(2*M);int k;
  for(k=0;k<30;k++){double s=sin(E),c=cos(E),d=(E-e*s-M)/(1-e*c-0.5*e*s*(E-e*s-M)/(1-e*c));E-=d;if(fabs(d)<1e-12)break;}
  double X=a*(cos(E)-e),Y=a*sq*sin(E); x[0]=X*cw-Y*sw;x[1]=X*sw+Y*cw;x[2]=0;}
static double rmin2;
static void f(double t,const double*y,double*d){ double c[3];comp(t,c);double r2=y[0]*y[0]+y[1]*y[1]+y[2]*y[2],dx=c[0]-y[0],dy=c[1]-y[1],dz=-y[2],s2=dx*dx+dy*dy+dz*dz,c2=c[0]*c[0]+c[1]*c[1];
  double q=G*mh/(r2*sqrt(r2)),s=G*mo/(s2*sqrt(s2)),u=G*mo/(c2*sqrt(c2)); if(s2<rmin2)rmin2=s2;
  d[0]=y[3];d[1]=y[4];d[2]=y[5];d[3]=-q*y[0]+s*dx-u*c[0];d[4]=-q*y[1]+s*dy-u*c[1];d[5]=-q*y[2]+s*dz;}
int main(int c,char**v){ double N=atof(v[1]),TOL=c>2?atof(v[2]):1e-8,ep,wp;char id[64];double Pb,m1,m2,Pp,ci,w,pp,pb,nd;
 while(scanf("%63s %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf",id,&Pb,&e,&m1,&m2,&Pp,&ci,&w,&pp,&pb,&nd,&ep,&wp)==13){
  mh=m1;mo=m2;n=TP/Pb;a=cbrt(G*(m1+m2)/(n*n));M0=pb;cw=cos(w);sw=sin(w);sq=sqrt(1-e*e);
  double np=TP/Pp,ap=cbrt(G*m1/(np*np)),V=np*ap,si=sqrt(fmax(0,1-ci*ci)),y[6],k[7][6],z[6],t=0,T=N*Pb,h=Pp/60;
  double x0=ap*cos(pp),y0=ap*sin(pp),vx=-V*sin(pp),vy=V*cos(pp);
  if(ep>0){double E=pp;for(int j=0;j<200;j++)E-=.7*(E-ep*sin(E)-pp)/(1-ep*cos(E));double b=sqrt(1-ep*ep),X=ap*(cos(E)-ep),Y=ap*b*sin(E),D=1-ep*cos(E),U=-V*sin(E)/D,W=V*b*cos(E)/D,cp=cos(wp),sp=sin(wp);x0=X*cp-Y*sp;y0=X*sp+Y*cp;vx=U*cp-W*sp;vy=U*sp+W*cp;}
  double q[3]={x0,y0*ci,y0*si},p[3]={vx,vy*ci,vy*si}; y[0]=q[0]*cos(nd)-q[1]*sin(nd);y[1]=q[0]*sin(nd)+q[1]*cos(nd);y[2]=q[2];y[3]=p[0]*cos(nd)-p[1]*sin(nd);y[4]=p[0]*sin(nd)+p[1]*cos(nd);y[5]=p[2];
  double lim=2*a*(1+e);lim*=lim;int ok=1,i;rmin2=1e9;f(t,y,k[0]);
  while(t<T){
   #define S(j,...) {double cc[]={__VA_ARGS__};for(i=0;i<6;i++){double s=0;for(int l=0;l<j;l++)s+=cc[l]*k[l][i];z[i]=y[i]+h*s;}}
   S(1,1./5) f(t+h/5,z,k[1]); S(2,3./40,9./40) f(t+.3*h,z,k[2]); S(3,44./45,-56./15,32./9) f(t+.8*h,z,k[3]);
   S(4,19372./6561,-25360./2187,64448./6561,-212./729) f(t+8*h/9,z,k[4]); S(5,9017./3168,-355./33,46732./5247,49./176,-5103./18656) f(t+h,z,k[5]);
   S(6,35./384,0,500./1113,125./192,-2187./6784,11./84) f(t+h,z,k[6]);
   double er=0; static const double E_[7]={71./57600,0,-71./16695,71./1920,-17253./339200,22./525,-1./40};
   double rs=sqrt(y[0]*y[0]+y[1]*y[1]+y[2]*y[2]),vs=sqrt(y[3]*y[3]+y[4]*y[4]+y[5]*y[5]);
   for(i=0;i<6;i++){double s=0;for(int l=0;l<7;l++)s+=E_[l]*k[l][i];s*=h/((i<3?rs:vs)*TOL);er+=s*s;} er=sqrt(er/6);
   if(er<=1){t+=h;for(i=0;i<6;i++){y[i]=z[i];k[0][i]=k[6][i];} double r2=z[0]*z[0]+z[1]*z[1]+z[2]*z[2]; if(r2>lim||r2<1e-4||rmin2<1e-4||!(r2==r2)){ok=0;break;}}
   h*=fmin(4,fmax(.2,.9*pow(er+1e-12,-.2)));
  } printf("%s %d %.6g\n",id,ok,t/Pb);} return 0;}
