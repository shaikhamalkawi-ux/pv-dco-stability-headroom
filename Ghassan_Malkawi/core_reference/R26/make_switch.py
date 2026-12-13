from pathlib import Path
import hashlib
p=Path(__file__).resolve().parent
src=p.parent/'r16/switching/combined.cpp';s=src.read_text();(p/'qa/UPSTREAM_SWITCH_SHA256.txt').write_text(hashlib.sha256(src.read_bytes()).hexdigest()+'  R16/switching/combined.cpp\n')
def change(a,b):
 global s
 assert s.count(a)==1,(a,s.count(a));s=s.replace(a,b)
# No changes to equations, carrier scheduler, energy definition, integration or gates.
change('int wavecap){','int wavecap,double target,double start,double ramp,double*tele){')
change('double t=0,stop=dur;','double t=0,stop=dur; double amplitudeMax=0,preMax=0,postMax=0,tailMax=0,phasePre=0,phasePost=0,phaseTail=0,winI=0,winPhase=0,winMod=0,peakT=0,lastExceed=-1; long long exceedStages=0; auto reference=[&](double q){return q<start?p.Vpcc:(ramp<=0?target:p.Vpcc+(target-p.Vpcc)*std::min(1.,(q-start)/ramp));};')
change('out[D+2]=ppq;','out[D+2]=ppq; tele[0]=0;tele[1]=p.Vpcc;tele[2]=hypot(y[L+8],y[L+9])/p.Ib;tele[3]=0;tele[4]=0;')
change('auto track=[&](const Diag &d){','auto track=[&](const Diag &d,double ts){double a=hypot(d.ia,(d.ib-d.ic)/SQ3)/p.Ib;double ph=std::max({std::abs(d.ia),std::abs(d.ib),std::abs(d.ic)})/p.Ib; if(a>amplitudeMax){amplitudeMax=a;peakT=ts;} if(a>1){lastExceed=std::max(lastExceed,ts);exceedStages++;} winI=std::max(winI,a);winPhase=std::max(winPhase,ph); if(ts<start){preMax=std::max(preMax,a);phasePre=std::max(phasePre,ph);}else{postMax=std::max(postMax,a);phasePost=std::max(phasePost,ph);}if(ts>=start+ramp){tailMax=std::max(tailMax,a);phaseTail=std::max(phaseTail,ph);}')
change('(hypot(ppd,ppq)-p.Vpcc*p.Vb)/p.Vb','(hypot(ppd,ppq)-reference(t)*p.Vb)/p.Vb')
change('mmax=std::max(mmax,mod);','mmax=std::max(mmax,mod);winMod=std::max(winMod,mod);')
change('track(d1);track(d2);track(d3);track(d4);','track(d1,ts);track(d2,ts+.5*h);track(d3,ts+.5*h);track(d4,ts+h);')
change('o[D+2]=accq/TA;}','o[D+2]=accq/TA;double*te=tele+(rows-1)*5;te[0]=na*TA;te[1]=reference(na*TA);te[2]=winI;te[3]=winPhase;te[4]=winMod;winI=winPhase=winMod=0;}')
change('diag[24]=nb;return rows;','diag[24]=nb;diag[25]=amplitudeMax;diag[26]=preMax;diag[27]=postMax;diag[28]=tailMax;diag[29]=phasePre;diag[30]=phasePost;diag[31]=phaseTail;diag[32]=peakT;diag[33]=lastExceed;diag[34]=exceedStages;return rows;')
(p/'combined_transition.cpp').write_text(s)
