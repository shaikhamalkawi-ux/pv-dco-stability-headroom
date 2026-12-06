from pairbound import *

class FactoredCarrier(Carrier):
    """Exact equal-Kp AC current feedback factorization; use intersections only."""
    def __init__(self,p,X,pp,t,mode='all'):
        super().__init__(p,X,pp,t,mode)
        a=p.p
        assert a[24]==a[26] and a[24].l==a[24].u
        i,j=X[23:25];ii=X[17:22];v=X[16]
        edc,ep=self.err[:2]
        rd=a[20]*edc+a[21]*ii[0];rq=a[22]*ep+a[23]*ii[1]
        b0=pp[0]+a[15]*(a[24]*rd+a[25]*ii[2])
        b1=pp[1]+a[15]*(a[26]*rq+a[27]*ii[3])
        x,y=rot(self.angle0,b0,b1)
        K=a[15]*a[24]/a[16];k=a[6]*(a[18]+self.td)
        raw=list(rot(self.halfphase,x-K*i-k*j,y-K*j+k*i))
        self.U=[meet(u,w) for u,w in zip(self.U,raw)]
        self.W=[meet(w,u) for w,u in zip(self.W,rot(-self.angle0-self.halfphase,*self.U))]
        ca,cb=[u/v for u in self.U]
        d=[HALF+ca,HALF-ca/2+S3*cb/2,HALF-ca/2-S3*cb/2]
        self.ad=[meet(q,r) for q,r in zip(self.ad,d)]
        self.mod=meet(self.mod,2*norm(*self.U)/v)

class SampleMapCarrier(FactoredCarrier):
    """Signed 2x2 affine current endpoint on complete AC carriers."""
    def __init__(self,p,X,pp,t,mode='all'):
        super().__init__(p,X,pp,t,mode)
        a=p.p;ii=X[17:22];edc,ep=self.err[:2]
        rd=a[20]*edc+a[21]*ii[0];rq=a[22]*ep+a[23]*ii[1]
        self.b=[pp[0]+a[15]*(a[24]*rd+a[25]*ii[2]),pp[1]+a[15]*(a[26]*rq+a[27]*ii[3])]
        self.rac=[Z,Z]
        self.map_count=0
    def advance(self,X,Y,end,t,h,ag,dg,aga,dga):
        p=self.p;a=p.p;lt=a[6]+a[7];rt=a[8]+a[9];H=hull(0,h);dt=iv(h);tt=hull(t,t+h)
        # Same physical AC/DC subsystem as Plant.rhs.
        fV=(Y[15]-iv(F(3,2))*sum((ag[j]*dot(COLS[j],Y[23:25]) for j in range(3)),Z))/a[5]
        s=[a[17]*cos(a[18]*tt),a[17]*sin(a[18]*tt)]
        fI=[(sum((ag[j]*(Y[16]*COLS[j][k]) for j in range(3)),Z)-s[k]-rt*Y[23+k])/lt for k in range(2)]
        dV=meet(self.dv+H*fV,Y[16]-self.x0[16]);dI=[meet(self.di[k]+H*fI[k],Y[23+k]-self.x0[23+k]) for k in range(2)]
        gd=[sum((aga[j]*(dV*COLS[j][k]) for j in range(3)),Z) for k in range(2)]
        self.rac=plus(self.rac,scale([gd[k]-s[k]-rt*dI[k] for k in range(2)],dt))
        end=super().advance(X,Y,end,t,h,ag,dg,aga,dga)
        if t+h-self.t==TA:
            K=a[15]*a[24]/a[16];k=a[6]*(a[18]+self.td);cs=cos(self.halfphase);sn=sin(self.halfphase);T=iv(TA)
            diag=ONE-T*rt/lt+T*(-K*cs-k*sn)/lt;cross=T*(k*cs-K*sn)/lt
            b=rot(self.angle0+self.halfphase,*self.b);x,y=self.x0[23:25]
            val=[diag*x-cross*y+(T*b[0]+self.rac[0])/lt,cross*x+diag*y+(T*b[1]+self.rac[1])/lt]
            for j in range(2):
                old=end[23+j];end[23+j]=meet(old,val[j]);self.di[j]=meet(self.di[j],end[23+j]-self.x0[23+j]);self.map_count+=int(old!=end[23+j])
        return end
