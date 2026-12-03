"""Independent two-domain Poisson / drift-diffusion reference. nm, ns, mol/m^3."""
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu
from scipy.special import exprel
from scipy.integrate import BDF, solve_ivp
from operator import index
AV=6.02214076e23
F=AV*1.602176634e-19
VT=1.380649e-23*300/1.602176634e-19
EPS=8.8541878128e-12
p0=1e25/AV
stock=p0*(1+np.exp(-2.5))/2

class Device:
    """Gate voltage in mV. Positive contact flux is outward from the film.

    The domain has configurable length (default 60 nm), 24 nm depth, n
    lateral cells and nz depth cells. The bottom
    n_film rows contain mobile holes and a negative fixed background.
    """
    def __init__(self,n,W,n_film=None,*,nz=None,length_nm=60.):
        n = index(n)
        if n<4 or n%2 or not np.isfinite(W): raise ValueError("invalid grid or offset")
        nz = n if nz is None else index(nz)
        if nz < 2:
            raise ValueError("nz must leave a row in both domains")
        if n_film is None:
            if nz % 2:
                raise ValueError("Specify n_film for an odd depth cell count")
            n_film = nz // 2
        if isinstance(n_film, (bool, np.bool_)):
            raise ValueError("n_film must count film rows")
        self.n_film = n_film = index(n_film)
        if not 0 < n_film < nz:
            raise ValueError("n_film must leave at least one cell in both domains")
        self.hole_contacts = nc = 2*n_film
        self.n,self.W=n,W
        self.nx,self.nz=n,nz
        length = np.asarray(length_nm)
        if length.ndim != 0 or length.dtype.kind not in "iuf" or not np.isfinite(length) or length <= 0:
            raise ValueError("Device length must be a positive finite length in nm")
        self.length_nm = float(length)
        self.dx=dx=self.length_nm/n
        self.dz=dz=24/nz
        self.vol=dx*dz
        self.N=N=n*nz
        self.H=H=n*n_film
        self.k=k=2*N+H
        self.L=k+2
        grid=np.arange(N).reshape(nz,n)
        def pairs(g):
            return (np.r_[g[:,:-1].ravel(),g[:-1,:].ravel()],
                    np.r_[g[:,1:].ravel(),g[1:,:].ravel()],
                    np.r_[np.full(g[:,:-1].size,dz/dx),np.full(g[:-1,:].size,dx/dz)])
        def incidence(v,left,right):
            i=np.arange(len(left))
            s=right<v
            return sp.csr_matrix((np.r_[np.ones(len(i)),-np.ones(s.sum())],(np.r_[i,i[s]],np.r_[left,right[s]])),(len(i),v))
        l,r,g=pairs(grid)
        u,v,h=pairs(grid[:n_film])
        self.contact=contact=np.r_[grid[:n_film,0],grid[:n_film,-1],grid[-1,:]]
        self.ind=ind=np.repeat([0,1,2],[n_film,n_film,n])
        self.gc=gc=np.where(ind==2,2*70*dx/dz,2*30*dz/dx)
        def coefficient(a,b):
            return np.where(l>=H,b,np.where(r<H,a,2*a*b/(a+b)))
        B=incidence(N,l,r)
        self.P=(B.T @ sp.diags(g*coefficient(30,70)) @ B +
                sp.diags(np.bincount(contact,gc,minlength=N))).tocsc()
        self.lu=splu(self.P)
        self.scale=F*1e-18*self.vol/EPS/VT
        self.Q=sp.csr_matrix((self.scale*np.r_[np.ones(N),-np.ones(N),np.ones(H)],
                  (np.arange(k)%N,np.arange(k))),shape=(N,k+2))
        self.mass=sp.bmat([[sp.eye(k+2),None],[-self.Q,self.P]],format='csc')
        self.l=np.r_[l,l+N,u+2*N,contact[:nc]+2*N]
        self.r=np.r_[r,r+N,v+2*N,np.full(nc,k+2)]
        ion=coefficient(.02,.10)*g
        self.gf=np.r_[ion,ion,.3*h,np.full(nc,.6*dz/dx)]
        self.i=len(g)
        A=incidence(k,self.l,self.r)
        self.T=(-A @ self.Q[:,:k].T/self.scale).tocsr()
        offset=np.where(np.arange(N)<H,W,0.)
        self.bc=np.r_[-B@offset,-B@offset,np.zeros(len(h)),np.where(ind[:nc]==1,-.03/VT,0.)]
        self.net=sp.csr_matrix((np.full(nc,F*1e-6),(ind[:nc],np.arange(len(self.gf)-nc,len(self.gf)))),shape=(2,len(self.gf)))
        self.div=sp.vstack([-A.T/self.vol,self.net],format='csr')
        self.zero=np.zeros(N)
    def setgate(self,gate):
        self.V=np.array([0.,-.03,gate*.001])/VT
        self.rhs=np.bincount(self.contact,self.gc*self.V[self.ind],minlength=self.N)
        self.rhs[:self.H]-=self.scale*p0
    def flux(self,y,jac=False):
        phi=self.lu.solve(self.rhs+self.Q@y)
        eta=self.T@phi+self.bc
        b=1/exprel(eta)
        cl=y[self.l];cr=np.append(y,p0)[self.r]
        if not jac:return phi,self.gf*((cl-cr)*b-cr*eta)
        small=np.abs(eta)<1.e-4
        bp=np.where(small,-.5+eta/6-eta**3/180,b*(1-b-eta)/np.where(small,1,eta))
        i=np.arange(len(b))
        deriv=sp.csr_matrix((np.r_[self.gf*b,(-self.gf*(b+eta))[:-self.hole_contacts]],
            (np.r_[i,i[:-self.hole_contacts]],np.r_[self.l,self.r[:-self.hole_contacts]])),(len(b),self.L))
        dv=sp.diags(self.gf*((cl-cr)*bp-cr))@self.T
        return sp.vstack([self.div@sp.hstack([deriv,dv]),
                          sp.csr_matrix((self.N,self.N+self.L))],format='csc')
    def integrate(self,y,times,gate,rtol):
        self.setgate(gate)
        dev=self
        # Eliminate electrostatics from the differential state. Use the
        # augmented sparse Newton system with algebraic last row for solves.
        class CoupledBDF(BDF):
            def __init__(self,*args,**kw):
                super().__init__(*args,jac=sp.eye(dev.L,format='csc'),**kw)
                self.D[2:]=0
                self.I=dev.mass
                self.jac=lambda t,x: dev.flux(x,True)
                self.J=self.jac(0,y)
                self.solve_lu=lambda lu,b: lu.solve(np.r_[b,dev.zero])[:dev.L]
        z=solve_ivp(lambda t,x:self.div@self.flux(x)[1],(0,times[-1]),y,t_eval=times,
                    method=CoupledBDF,rtol=rtol,atol=rtol*.01)
        if not z.success or not np.isfinite(z.y).all() or z.y[:-2].min() < -1e-8:
            raise ValueError(z.message)
        return z.y.T
    def read(self,y,gate,q0=None):
        self.setgate(gate)
        N,H,n=self.N,self.H,self.n
        p,f=self.flux(y)
        q=EPS*VT*1e12*np.bincount(self.ind,self.gc*(self.V[self.ind]-p[self.contact]))
        if q0 is None:return q
        cur=self.net@f*1000
        acc=np.r_[y[-2:],0]-q+q0
        start=self.nz*(n-1)+n*(self.n_film-1)
        j=[-f[k:k+n].sum()/self.length_nm for k in (start,start+self.i)]
        a=y[:N];b=y[N:2*N];c=y[2*N:-2]
        total=a.sum()-b.sum()+(c-p0).sum()
        unit=AV*self.vol*1e-27
        return dict(ID=cur[1],IS=cur[0],Qs=q[0],Qd=q[1],Qg=q[2],Sacc=acc[0],Dacc=acc[1],Gacc=acc[2],
          Scond=y[-2],Dcond=y[-1],J_Na=j[0],J_Cl=j[1],Na=a[:H].sum()*unit,Cl=b[:H].sum()*unit,
          pbar=c.mean(),inv_mM=max(abs(a.mean()-stock),abs(b.mean()-stock)),kcl_pCm=abs(acc.sum()),
          gauss_pCm=abs(total*self.vol*F*1e-6+q.sum()))
    def fields(self,y,gate):
        self.setgate(gate)
        n,N=self.n,self.N
        phi,flux=self.flux(y)
        out=dict(phi=VT*phi.reshape(self.nz,n),Na=y[:N].reshape(self.nz,n),Cl=y[N:2*N].reshape(self.nz,n),
                 p=y[2*N:-2].reshape(self.n_film,n))
        out['hole_ec_potential']=out['phi'][:self.n_film]+VT*np.log(out['p']/p0)
        for j,name in enumerate(['Na_J','Cl_J','je']):
            nz=self.nz if j<2 else self.n_film
            r=flux[j*self.i:]*(F if j==2 else 1)
            nxfaces=(n-1)*nz
            a=np.zeros((nz,n+1));b=np.zeros((nz+1,n))
            a[:,1:-1]=r[:nxfaces].reshape(nz,n-1)/self.dz
            b[1:-1]=r[nxfaces:nxfaces+n*(nz-1)].reshape(nz-1,n)/self.dx
            if j==2:a[:,0]=-r[-self.hole_contacts:-nz]/self.dz; a[:,-1]=r[-nz:]/self.dz
            out[name+'x']=a;out[name+'z']=b
        return out
