from r45 import *
from itertools import combinations
AXES=[(1,0),(0,1)]
D=AXES+DIRECTIONS

def vertices(box,zz):
    # Vertex coordinates in units of B^-1, (nx,ny,den), den>0.
    hp=[]
    for (a,b),z in zip(D,list(box)+list(zz)):
        hp.extend(((a,b,z.u),(-a,-b,-z.l)))
    out=set()
    for (a,b,c),(d,e,f) in combinations(hp,2):
        det=a*e-b*d
        if not det:continue
        x=c*e-b*f;y=a*f-c*d
        if det<0:x,y,det=-x,-y,-det
        if all(g*x+j*y<=k*det for g,j,k in hp):out.add((x,y,det))
    if not out:raise ValueError('empty support polygon')
    return out

def linear(V,a,b):
    l=None;u=None
    for x,y,d in V:
        lo=(min(a.l*x,a.u*x)+min(b.l*y,b.u*y))//(d*B)
        hi=ceil(max(a.l*x,a.u*x)+max(b.l*y,b.u*y),d*B)
        l=lo if l is None else min(l,lo);u=hi if u is None else max(u,hi)
    return I(l,u)

def polygon_norm(V):
    n=max(ceil(x*x+y*y,d*d) for x,y,d in V);k=isqrt(n)
    return I(0,k+(k*k<n))

class PolygonDirections(Directions):
    def __init__(self,p,a,r,X):
        super().__init__(p,a,r,X);self.x0=None;self.rq=None;self.dq=None;self.npoly=0;self.naxis=0
    def start(self,X):
        super().start();self.x0=list(X[23:25]);self.V0=vertices(self.x0,self.z);self.rq=[Z]*len(DIRECTIONS);self.dq=[Z]*len(DIRECTIONS)
    def path_bound(self,X,Y,t,h,ag,aga,carrier):
        parent=super().path_bound(X,Y,t,h,ag,aga)
        p=self.p.p;lt=p[6]+p[7];rt=p[8]+p[9];H=hull(0,h);dt=iv(h);tt=hull(t,t+h)
        fV=(Y[15]-iv(F(3,2))*sum((ag[j]*dot(COLS[j],Y[23:25]) for j in range(3)),Z))/p[5]
        dV=meet(carrier.dv+H*fV,Y[16]-carrier.x0[16]);s=[p[17]*cos(p[18]*tt),p[17]*sin(p[18]*tt)]
        for j,q in enumerate(DIRECTIONS):
            col=[proj(q,c) for c in COLS];zp=self.path[j];z0=self.carrier0[j]
            def f(g):return (sum((g[k]*Y[16]*col[k] for k in range(3)),Z)-proj(q,s)-rt*zp)/lt
            dqpath=meet(self.dq[j]+H*f(ag),zp-z0)
            self.rq[j]+=dt*(sum((aga[k]*(dV*col[k]) for k in range(3)),Z)-proj(q,s)-rt*dqpath)
            self.dq[j]=meet(self.dq[j]+dt*f(aga),self.next[j]-z0)
        V=vertices(Y[23:25],self.path);new=(polygon_norm(V)/p[16]).u;self.npoly+=int(new<parent)
        return min(parent,new)
    def advance(self,end,carrier,t,h):
        p=self.p.p;lt=p[6]+p[7];rt=p[8]+p[9]
        if t+h-carrier.t==TA:
            K=p[15]*p[24]/p[16];k=p[6]*(p[18]+carrier.td);cs=cos(carrier.halfphase);sn=sin(carrier.halfphase);T=iv(TA)
            diag=ONE-T*rt/lt+T*(-K*cs-k*sn)/lt;cross=T*(k*cs-K*sn)/lt
            b=rot(carrier.angle0+carrier.halfphase,*carrier.b)
            for j,q in enumerate(DIRECTIONS):
                a,c=q;rr=meet(self.rq[j],proj(q,carrier.rac));val=linear(self.V0,a*diag+c*cross,c*diag-a*cross)+(T*proj(q,b)+rr)/lt
                self.next[j]=meet(self.next[j],val)
        end=super().advance(end,carrier,t,h)
        V=vertices(end[23:25],self.z)
        for j,q in enumerate(AXES):
            old=end[23+j];end[23+j]=meet(old,linear(V,iv(q[0]),iv(q[1])));self.naxis+=int(old!=end[23+j])
        self.z=[meet(z,linear(V,iv(q[0]),iv(q[1]))) for q,z in zip(DIRECTIONS,self.z)]
        self.dq=[meet(d,z-z0) for d,z,z0 in zip(self.dq,self.z,self.carrier0)]
        return end
    def state(self):return dict(super().state(),delta=encode(self.dq),residual=encode(self.rq),polygon_gate_tightened=self.npoly,polygon_axis_contractions=self.naxis)

class CoupledPV(SignedPV):
    def __init__(self,p,a,r,X):
        super().__init__(p,a,r,X);self.C,self.L,self.U=p.p[:3];self.ki=(self.L/self.C).sqrt();self.ku=(self.U/self.C).sqrt();self.center=[];self.r=[];self.nc=0;self.npath=0
        for m in range(3):
            j=5*m;c=list(map(pt,X[j:j+3]));self.center.append(c);self.r.append(self.energy([x-y for x,y in zip(X[j:j+3],c)]).u)
    def energy(self,e):return (e[0].sq()+(self.ki*e[1]).sq()+(self.ku*e[2]).sq()).sqrt()
    def bound(self,X,Y,h,dg,dga,dd,t,tb):
        V=super().bound(X,Y,h,dg,dga);p=self.p;lo=t-(tb-TB);hi=lo+h
        d0=[F(d.mid(),B) for d in dd];edges=sorted({lo,hi}|{e for d in d0 for e in (TB*(1-d)/2,TB*(1+d)/2) if lo<e<hi})
        paths=[None]*3
        for m in range(3):
            j=5*m;self.r[m]=min(self.r[m],self.energy([x-c for x,c in zip(X[j:j+3],self.center[m])]).u)
        for l,u in zip(edges,edges[1:]):
            span=u-l;ds=iv(span);q0=[int(not(TB*(1-d)/2<(l+u)/2<TB*(1+d)/2)) for d in d0]
            Q=[ONE-gate_average(d,l,u,TB) for d in dd];mismatch=[Q[m] if q0[m]==0 else ONE-Q[m] for m in range(3)]
            im=[pt(Y[5*m+1]) for m in range(3)];line=pt(Y[15]);newc=[];newr=[]
            for m in range(3):
                j=5*m;v,i,w=self.center[m];coef=[p.w[g]/40-(ONE if g==m else Z) for g in range(3)]
                f0=pt(sum((coef[g]*q0[g]*im[g] for g in range(3)),Z)-line/40)
                def rhs(c):
                    v,i,w=c;return [(ipvc(v,p.P[m])-i)/self.C,(v-q0[m]*w)/self.L,(q0[m]*i+f0)/self.U]
                c0=[v,i,w];mid=[pt(c+ds*f/2) for c,f in zip(c0,rhs(c0))];c1=[pt(c+ds*f) for c,f in zip(c0,rhs(mid))];cp=[a.hull(b) for a,b in zip(c0,c1)]
                res=[f-(b-a)/ds for f,a,b in zip(rhs(cp),c0,c1)]
                common=mag(sum((coef[g]*q0[g]*im[g] for g in range(3)),Z)-line/40-f0)+mag(Y[15]-line)/40
                common+=sum((mag(coef[g])*(Q[g]*mag(Y[5*g+1]-im[g])+mismatch[g]*mag(im[g])) for g in range(3)),Z)
                gateforce=((self.ki*cp[2]/self.L).sq()+(self.ku*cp[1]/self.U).sq()).sqrt()
                inc=ds*(self.energy(res)+mismatch[m]*gateforce+self.ku*common/self.U)
                rad=self.r[m]+inc.u;newc.append(c1);newr.append(rad);R=I(-rad,rad)
                path=[cp[k]+R/s for k,s in enumerate([ONE,self.ki,self.ku])]
                paths[m]=path if paths[m] is None else [a.hull(b) for a,b in zip(paths[m],path)]
            self.center,self.r=newc,newr
        self.energy_path=paths
        for m in range(3):
            j=5*m
            for k in range(3):
                old=V[j+k];V[j+k]=meet(old,paths[m][k]);self.npath+=int(old!=V[j+k])
        return V
    def advance(self,end):
        end=super().advance(end)
        for m in range(3):
            j=5*m;R=I(-self.r[m],self.r[m]);c=self.center[m]
            for k,s in enumerate([ONE,self.ki,self.ku]):
                old=end[j+k];end[j+k]=meet(old,c[k]+R/s);self.nc+=int(old!=end[j+k])
        return end
    def state(self):return dict(super().state(),energy_center=[encode(c) for c in self.center],energy_radius=[str(r) for r in self.r],energy_path=[encode(c) for c in self.energy_path],energy_endpoint_contractions=self.nc,energy_path_contractions=self.npath)
