#include <cmath>
#include <algorithm>
#include <array>
#include <vector>
#include <limits>
// Independent circuit integrator. Inputs: 3 groups x 10 DCOs x 5 states plus ten global states.
// y[158],y[159] are stationary current components; y[157] relative PLL angle.
constexpr int K=3,N=10,L=150,D=160;
constexpr double SQ3=1.7320508075688772935, PI=3.14159265358979323846;
struct Params {double Cpv,Ld,Cdc,Rline,Lline,Cinv,Lf,Lg,Rf,Rg,Ka,T1,T2,Kpwm,Vdc,Vb,Ib,Vs,omega,Vpcc,Kp1,Ki1,Kp2,Ki2,Kp3,Ki3,Kp4,Ki4,Kpp,Kip,errbase;double w[3],a[30],b[30],i0[30],vref[30];};
struct Diag {double energy,ppd,ppq,pa,pb,pc,va,vb,vc,ia,ib,ic,dmin,dmax,kvl,imin,vpvmin,vpvmax,vomin,ipvmin;};
static inline void rot(double q,double x,double y,double &a,double &b){double c=cos(q),s=sin(q);a=c*x-s*y;b=s*x+c*y;}
static inline double energy(const double*y,const Params&p){double e=p.Lline*y[L]*y[L]+.5*p.Cinv*y[L+1]*y[L+1]+.75*(p.Lf+p.Lg)*(y[L+8]*y[L+8]+y[L+9]*y[L+9]);for(int m=0;m<K;m++)for(int n=0;n<N;n++){int j=50*m+5*n;e+=.5*p.w[m]*(p.Cpv*y[j]*y[j]+p.Ld*y[j+1]*y[j+1]+p.Cdc*y[j+2]*y[j+2]);}return e;}
static inline Diag rhs(double t,const double*y,double*dy,const Params&p,double ca,double cb,double td,const double*held){
  Diag d{};d.dmin=1;d.dmax=0;d.imin=d.vpvmin=d.vomin=d.ipvmin=1e100;d.vpvmax=-1e100;double boost[30],avg[3]={},vprime=0,psum=0;
  for(int m=0;m<K;m++)for(int n=0;n<N;n++){int k=10*m+n,j=5*k;double v=y[j],i=y[j+1],vo=y[j+2],e=(v-p.vref[k])/p.errbase;double raw=p.Kpwm*p.Ka*(y[j+3]+(p.T1-p.T2)*y[j+4]);d.dmin=std::min(d.dmin,raw);d.dmax=std::max(d.dmax,raw);double u=held[k];double ipv=p.i0[k]*(1-p.a[k]*(exp(v*p.b[k])-1));d.imin=std::min(d.imin,i);d.vpvmin=std::min(d.vpvmin,v);d.vpvmax=std::max(d.vpvmax,v);d.vomin=std::min(d.vomin,vo);d.ipvmin=std::min(d.ipvmin,ipv);boost[k]=(1-u)*i;avg[m]+=boost[k]/N;vprime+=p.w[m]*vo/40.;psum+=p.w[m]*v*ipv;dy[j]=(ipv-i)/p.Cpv;dy[j+1]=(v-(1-u)*vo)/p.Ld;dy[j+3]=e;dy[j+4]=(e-y[j+4])/p.T2;}
  double common=-y[L]/40.;for(int m=0;m<K;m++)common+=p.w[m]*avg[m]/40.;for(int m=0;m<K;m++)for(int n=0;n<N;n++){int k=m*10+n;dy[5*k+2]=(boost[k]-avg[m]+common)/p.Cdc;}
  double idc=y[L],vdc=y[L+1],ia=y[L+8],ib=y[L+9];double sa=p.Vs*cos(p.omega*t),sb=p.Vs*sin(p.omega*t);double va=vdc*ca,vb=vdc*cb,rt=p.Rg+p.Rf,lt=p.Lg+p.Lf;
  double dia=(va-sa-rt*ia)/lt,dib=(vb-sb-rt*ib)/lt;double pa=sa+p.Rg*ia+p.Lg*dia,pb=sb+p.Rg*ib+p.Lg*dib;
  dy[L]=(vprime-vdc-2*p.Rline*idc)/(2*p.Lline);dy[L+1]=(idc-1.5*(va*ia+vb*ib)/vdc)/p.Cinv;
  for(int j=2;j<=6;j++)dy[L+j]=0;dy[L+7]=td;dy[L+8]=dia;dy[L+9]=dib;
  rot(-(p.omega*t+y[L+7]),pa,pb,d.ppd,d.ppq);
  d.energy=psum-1.5*(sa*ia+sb*ib)-2*p.Rline*idc*idc-1.5*rt*(ia*ia+ib*ib);
  d.ia=ia;d.ib=-.5*ia+.5*SQ3*ib;d.ic=-.5*ia-.5*SQ3*ib;d.va=va;d.vb=-.5*va+.5*SQ3*vb;d.vc=-.5*va-.5*SQ3*vb;d.pa=pa;d.pb=-.5*pa+.5*SQ3*pb;d.pc=-.5*pa-.5*SQ3*pb;
  d.kvl=std::max(std::abs(va-pa-p.Rf*ia-p.Lf*dia),std::abs(vb-pb-p.Rf*ib-p.Lf*dib));return d;
}
// Scheduler: exact carrier boundaries at multiples of 40/50 us, merged pulse edges.
// Every event changes a held command or a binary switch; no interpolation across events.
struct Edge{double t;int j;double u;};
extern "C" int simulate(const Params*p_,const double*y0,const double*pp0,int dsw,int asw,double dtmax,double dur,double*out,double*diag,double*wave,int wavecap,double target,double start,double ramp,double*tele,double*winout){
 const Params&p=*p_;double y[D],z[D],k1[D],k2[D],k3[D],k4[D];std::copy(y0,y0+D,y);
 constexpr double TA=50e-6,TB=40e-6;double ppd=pp0[0],ppq=pp0[1],e0=energy(y,p),ei=0,absflow=0;
 double mmax=0,dmin=1,dmax=0,emax=0,cmax=0,kmax=0,imax=0,vmin=y[L+1],vmax=vmin,edgeerr=0,imin=1e100,vpvmin=1e100,vpvmax=-1e100,vomin=1e100,ipvmin=1e100;
 double dcmd[30]={},du[30]={},dacc[30]={},acmd[3]={},au[3]={},aacc[3]={},accd=0,accq=0,td=0,edc=0,ep=0,ed=0,eq=0,epll=0;
 long long steps=0; int rows=1,wi=0,status=0,na=0,nb=0,ia=0,ib=0,nea=0,neb=0;Edge ae[6],be[60];
 double t=0,stop=dur; double amplitudeMax=0,preMax=0,postMax=0,tailMax=0,phasePre=0,phasePost=0,phaseTail=0,winI=0,winPhase=0,winMod=0,peakT=0,lastExceed=-1; long long exceedStages=0; auto reference=[&](double q){return q<start?p.Vpcc:(ramp<=0?target:p.Vpcc+(target-p.Vpcc)*std::min(1.,(q-start)/ramp));};std::copy(y,y+D,out);out[D]=0;out[D+1]=ppd;out[D+2]=ppq; tele[0]=0;tele[1]=p.Vpcc;tele[2]=hypot(y[L+8],y[L+9])/p.Ib;tele[3]=0;tele[4]=0;
 auto track=[&](const Diag &d,double ts){double a=hypot(d.ia,(d.ib-d.ic)/SQ3)/p.Ib;double ph=std::max({std::abs(d.ia),std::abs(d.ib),std::abs(d.ic)})/p.Ib; double* ww=winout+4*(na-1); if(a>ww[0]){ww[0]=a;ww[2]=ts;} if(ph>ww[1]){ww[1]=ph;ww[3]=ts;} if(a>amplitudeMax){amplitudeMax=a;peakT=ts;} if(a>1){lastExceed=std::max(lastExceed,ts);exceedStages++;} winI=std::max(winI,a);winPhase=std::max(winPhase,ph); if(ts<start){preMax=std::max(preMax,a);phasePre=std::max(phasePre,ph);}else{postMax=std::max(postMax,a);phasePost=std::max(phasePost,ph);}if(ts>=start+ramp){tailMax=std::max(tailMax,a);phaseTail=std::max(phaseTail,ph);}kmax=std::max(kmax,d.kvl);imax=std::max(imax,std::max({std::abs(d.ia),std::abs(d.ib),std::abs(d.ic)}));imin=std::min(imin,d.imin);vpvmin=std::min(vpvmin,d.vpvmin);vpvmax=std::max(vpvmax,d.vpvmax);vomin=std::min(vomin,d.vomin);ipvmin=std::min(ipvmin,d.ipvmin);};
 const double tol=5e-17;const int totalA=llround(dur/TA),totalB=llround(dur/TB);
 while(t<stop-tol){
  if(std::abs(t-na*TA)<tol){
   if(na>0){for(int j=0;j<3;j++)if(asw)edgeerr=std::max(edgeerr,std::abs(aacc[j]/TA-acmd[j]));y[L+2]+=TA*edc;y[L+3]+=TA*ep;y[L+4]+=TA*ed;y[L+5]+=TA*eq;y[L+6]+=TA*epll;ppd=accd/TA;ppq=accq/TA;}
   double angle=p.omega*t+y[L+7],id,iq;rot(-angle,y[L+8],y[L+9],id,iq);edc=(y[L+1]-p.Vdc)/p.Vdc;ep=(hypot(ppd,ppq)-reference(t)*p.Vb)/p.Vb;ed=p.Kp1*edc+p.Ki1*y[L+2]-id/p.Ib;eq=p.Kp2*ep+p.Ki2*y[L+3]-iq/p.Ib;epll=ppq/p.Vb;td=p.Kpp*epll+p.Kip*y[L+6];
   double ud=p.Vb*(p.Kp3*ed+p.Ki3*y[L+4]),uq=p.Vb*(p.Kp4*eq+p.Ki4*y[L+5]),ca,cb;rot(angle+.5*TA*(p.omega+td),ppd+ud-p.Lf*(p.omega+td)*iq,ppq+uq+p.Lf*(p.omega+td)*id,ca,cb);ca/=y[L+1];cb/=y[L+1];double mod=2*hypot(ca,cb);mmax=std::max(mmax,mod);winMod=std::max(winMod,mod);if(!std::isfinite(mod)||mod>=1||y[L+1]<=1){status=1;break;}
   acmd[0]=.5+ca;acmd[1]=.5-.5*ca+.5*SQ3*cb;acmd[2]=.5-.5*ca-.5*SQ3*cb;nea=0;ia=0;accd=accq=0;
   for(int j=0;j<3;j++){aacc[j]=0;au[j]=asw?0:acmd[j];if(asw){ae[nea++]={na*TA+.5*TA*(1-acmd[j]),j,1};ae[nea++]={na*TA+.5*TA*(1+acmd[j]),j,0};}}std::sort(ae,ae+nea,[](Edge a,Edge b){return a.t<b.t;});na++;
  }
  if(std::abs(t-nb*TB)<tol){
   if(nb>0)for(int j=0;j<30;j++)if(dsw)edgeerr=std::max(edgeerr,std::abs(dacc[j]/TB-dcmd[j]));
   neb=0;ib=0;for(int j=0;j<30;j++){double raw=p.Kpwm*p.Ka*(y[5*j+3]+(p.T1-p.T2)*y[5*j+4]);dmin=std::min(dmin,raw);dmax=std::max(dmax,raw);if(!std::isfinite(raw)||raw<=1e-6||raw>=.999999){status=3;break;}dcmd[j]=raw;du[j]=dsw?0:raw;dacc[j]=0;if(dsw){be[neb++]={nb*TB+.5*TB*(1-raw),j,1};be[neb++]={nb*TB+.5*TB*(1+raw),j,0};}}
   if(status)break;std::sort(be,be+neb,[](Edge a,Edge b){return a.t<b.t;});nb++;
  }
  while(ia<nea&&ae[ia].t<=t+tol){au[ae[ia].j]=ae[ia].u;ia++;}while(ib<neb&&be[ib].t<=t+tol){du[be[ib].j]=be[ib].u;ib++;}
  double end=std::min({na*TA,nb*TB,stop,ia<nea?ae[ia].t:stop,ib<neb?be[ib].t:stop});double seg=end-t;
  if(seg<=0){status=8;break;}double aa=(2./3)*(au[0]-.5*(au[1]+au[2])),bb=(au[1]-au[2])/SQ3;
  if(asw)for(int j=0;j<3;j++)aacc[j]+=seg*au[j];if(dsw)for(int j=0;j<30;j++)dacc[j]+=seg*du[j];
  int sub=std::max(1,int(ceil(seg/dtmax)));double h=seg/sub;
  for(int r=0;r<sub;r++){double ts=t+r*h;Diag d1=rhs(ts,y,k1,p,aa,bb,td,du);
   if(wi<wavecap && ts<.002){double*w=wave+wi++*16;w[0]=ts;w[1]=d1.va;w[2]=d1.vb;w[3]=d1.vc;w[4]=d1.ia;w[5]=d1.ib;w[6]=d1.ic;w[7]=d1.pa;w[8]=d1.pb;w[9]=d1.pc;w[10]=y[L+1];w[11]=du[0];w[12]=dcmd[0];w[13]=y[0];w[14]=y[1];w[15]=y[2];}
   for(int l=0;l<D;l++)z[l]=y[l]+.5*h*k1[l];Diag d2=rhs(ts+.5*h,z,k2,p,aa,bb,td,du);for(int l=0;l<D;l++)z[l]=y[l]+.5*h*k2[l];Diag d3=rhs(ts+.5*h,z,k3,p,aa,bb,td,du);for(int l=0;l<D;l++)z[l]=y[l]+h*k3[l];Diag d4=rhs(ts+h,z,k4,p,aa,bb,td,du);for(int l=0;l<D;l++)y[l]+=h/6*(k1[l]+2*k2[l]+2*k3[l]+k4[l]);steps++;
   accd+=h/6*(d1.ppd+2*d2.ppd+2*d3.ppd+d4.ppd);accq+=h/6*(d1.ppq+2*d2.ppq+2*d3.ppq+d4.ppq);ei+=h/6*(d1.energy+2*d2.energy+2*d3.energy+d4.energy);absflow+=h/6*(std::abs(d1.energy)+2*std::abs(d2.energy)+2*std::abs(d3.energy)+std::abs(d4.energy));track(d1,ts);track(d2,ts+.5*h);track(d3,ts+.5*h);track(d4,ts+h);
  }
  t=end;
  if(std::abs(t-na*TA)<tol){ // record before next PI update, but add update to stored state for exact R14 strobe convention
   double vrefsum=0;for(int j=2;j<50;j+=5)vrefsum+=y[j];for(int m=1;m<3;m++){double sm=0;for(int j=2;j<50;j+=5)sm+=y[m*50+j];cmax=std::max(cmax,std::abs(sm-vrefsum));}emax=std::max(emax,std::abs(energy(y,p)-e0-ei));vmin=std::min(vmin,y[L+1]);vmax=std::max(vmax,y[L+1]);
   bool ok=true;for(int l=0;l<D;l++)if(!std::isfinite(y[l]))ok=false;if(!ok||y[L+1]<.8*p.Vdc||y[L+1]>1.2*p.Vdc){status=2;break;}if(imin<=0||vpvmin<=0||vomin<=0){status=4;break;}
   if(na%400==0){double*o=out+rows++*(D+3);std::copy(y,y+D,o);o[L+2]+=TA*edc;o[L+3]+=TA*ep;o[L+4]+=TA*ed;o[L+5]+=TA*eq;o[L+6]+=TA*epll;o[D]=na*TA;o[D+1]=accd/TA;o[D+2]=accq/TA;double*te=tele+(rows-1)*5;te[0]=na*TA;te[1]=reference(na*TA);te[2]=winI;te[3]=winPhase;te[4]=winMod;winI=winPhase=winMod=0;}
  }
 }
 if(status==0){if(na!=totalA||nb!=totalB||std::abs(t-stop)>tol)status=8;else{for(int j=0;j<3;j++)if(asw)edgeerr=std::max(edgeerr,std::abs(aacc[j]/TA-acmd[j]));for(int j=0;j<30;j++)if(dsw)edgeerr=std::max(edgeerr,std::abs(dacc[j]/TB-dcmd[j]));}}
 diag[0]=status;diag[1]=rows;diag[2]=mmax;diag[3]=dmin;diag[4]=dmax;diag[5]=emax;diag[6]=emax/(e0+absflow);diag[7]=cmax;diag[8]=kmax;diag[9]=imax;diag[10]=vmin;diag[11]=vmax;diag[12]=edgeerr;diag[13]=steps;diag[14]=wi;diag[15]=ei;diag[16]=energy(y,p)-e0;diag[17]=imin;diag[18]=vpvmin;diag[19]=vpvmax;diag[20]=vomin;diag[21]=ipvmin;diag[22]=t;diag[23]=na;diag[24]=nb;diag[25]=amplitudeMax;diag[26]=preMax;diag[27]=postMax;diag[28]=tailMax;diag[29]=phasePre;diag[30]=phasePost;diag[31]=phaseTail;diag[32]=peakT;diag[33]=lastExceed;diag[34]=exceedStages;return rows;
}
