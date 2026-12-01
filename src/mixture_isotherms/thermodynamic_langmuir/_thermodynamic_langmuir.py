"""Binary adsorbed-solution activity and pure thermodynamic Langmuir equations."""
import math
from functools import lru_cache
import numpy as np
from scipy.optimize import brentq
from scipy.special import expit


def binary_anrtl_loggamma(x,tau12,alpha=.3):
    """Tun & Chen2020 Eqs4-5; x=[x1,x2], tau21=-tau12.

    The second expression is algebraically rewritten with the same denominator.
    No vacancy enters this binary adsorbed-solution composition.
    """
    x=np.asarray(x)
    G=math.exp(-alpha*tau12)
    D=x[0]*G+x[1]
    return np.array([x[1]**2*tau12*(G-1)/D**2,
                     x[0]**2*tau12*G*(G-1)/D**2])


class ThermodynamicLangmuir:
    """Pure tL, Tun2020 Eqs10-15 / Chang2020.

    capacity in mol/kg, K in bar^-1, tau dimensionless. Integrable pure
    interface for IAST/RAST. The analytic spreading potential follows from
    integrating n dln(f), and is independently checked by quadrature.
    """
    def __init__(self,capacity,K,tau,alpha=.3):
        if not np.isfinite([capacity,K,tau,alpha]).all() or capacity<=0 or K<=0 or alpha!=.3:
            raise ValueError('Positive finite capacity/K and alpha=.3 required')
        self.capacity,self.K,self.tau,self.alpha=map(float,(capacity,K,tau,alpha))
        self.G=math.exp(-alpha*tau)

    def _at_u(self,u):
        theta=np.array([expit(u),expit(-u)])
        gamma=binary_anrtl_loggamma(theta,self.tau,self.alpha)
        D=theta[0]*self.G+theta[1]
        excess_curvature=-2*self.tau*self.G*(self.G-1)/D**3
        logf=u+gamma[0]-gamma[1]-math.log(self.K)
        logf_slope=1+theta.prod()*excess_curvature
        return float(logf),float(logf_slope),theta,gamma

    def evaluate_log(self,logf):
        if logf==-np.inf:return 0.,0.,0.
        if not np.isfinite(logf):raise ValueError('Nonfinite log fugacity')
        center=logf+math.log(self.K)
        width=max(20.,4*abs(self.tau)+10.)
        for _ in range(8):
            lo,hi=center-width,center+width
            if self._at_u(lo)[0]<=logf<=self._at_u(hi)[0]:break
            width*=2
        else:raise RuntimeError('tL fugacity root not bracketed')
        u=brentq(lambda v:self._at_u(v)[0]-logf,lo,hi,xtol=2e-13,rtol=2e-14)
        _,response,theta,gamma=self._at_u(u)
        n=self.capacity*theta[0]
        slope=self.capacity*theta.prod()/response
        psi=self.capacity*(float(np.logaddexp(0.,u))-gamma[1])
        return float(n),float(slope),float(psi)

    def loading(self,f):
        if f<0:raise ValueError('Negative fugacity')
        return self.evaluate_log(-np.inf if f==0 else math.log(f))[0]

    def spreading_pressure(self,f):
        if f<0:raise ValueError('Negative fugacity')
        return self.evaluate_log(-np.inf if f==0 else math.log(f))[2]

    def henry(self):
        gamma=binary_anrtl_loggamma([0.,1.],self.tau,self.alpha)
        return self.capacity*self.K*math.exp(-float(gamma[0]))


class PredictiveANRTL:
    """Tun & Chen2020 AST-aNRTL, DOI10.1002/aic.16243 Eqs1-16.

    tau12=tau1phi-tau2phi is determined exclusively by independent pure tL
    fits. Constant-temperature aNRTL has no spreading-pressure dependence;
    the AST reciprocal-loading rule therefore needs no excess-area term.
    """
    def __init__(self,pure):
        if len(pure)!=2:raise ValueError('Binary tL inputs required')
        self.pure=tuple(pure)
        self.tau12=pure[0].tau-pure[1].tau
        self.metadata={'route':'aNRTL_tL_predictive','name':'Predictive AST-aNRTL with tL inputs',
            'reference_doi':'10.1002/aic.16243','analytical_reciprocal':True,
            'binary_calibrated':False,'cross_rule':'tau12=tau1phi-tau2phi; Eq16',
            'temperature_transfer':False,'area_convention':'standard AST harmonic inverse loading; gamma independent of spreading pressure',
            'distinct_from':'Hamid2022 gL with explicit vacancy and molecular areas'}

    @lru_cache(maxsize=1024)
    def _solve(self,f1,f2):
        f=np.array([f1,f2],dtype=float)
        if np.any(f<0) or not np.isfinite(f).all():raise ValueError('Invalid fugacity')
        if np.count_nonzero(f)<2:
            n=np.zeros(2);J=np.zeros((2,2));p0=np.full(2,np.nan)
            for i in np.flatnonzero(f):
                n[i],J[i,i],_=self.pure[i].evaluate_log(math.log(f[i]));p0[i]=f[i]
            return {'n':n,'J':J,'P0':p0,'relative_spreading_residual':0.,'x':np.array([float(f1>0),float(f2>0)])}
        logf=np.log(f)
        def at_z(z):
            logx=np.array([-np.logaddexp(0.,-z),-np.logaddexp(0.,z)])
            x=np.exp(logx)
            gamma=binary_anrtl_loggamma(x,self.tau12)
            logp=logf-logx-gamma
            vals=np.array([p.evaluate_log(v) for p,v in zip(self.pure,logp)])
            return x,logp,vals
        def residual(z):
            values=at_z(z)[2]
            return values[0,2]-values[1,2]
        center=float(logf[0]-logf[1]);width=8.
        for _ in range(10):
            lo,hi=center-width,center+width
            if residual(lo)>=0 and residual(hi)<=0:break
            width*=2
        else:raise RuntimeError('aNRTL composition root not bracketed')
        z=brentq(residual,lo,hi,xtol=2e-13,rtol=2e-14,maxiter=150)
        x,logp,vals=at_z(z)
        n0,slope,psi=vals.T
        dx=np.array([x[0]*x[1],-x[0]*x[1]])
        dgamma=np.imag(binary_anrtl_loggamma(x+1e-25j*dx,self.tau12))/1e-25
        a=-np.array([x[1],-x[0]])-dgamma
        Fz=n0[0]*a[0]-n0[1]*a[1]
        if Fz>=0:raise RuntimeError('Nonmonotone aNRTL composition closure')
        dz=-np.array([n0[0],-n0[1]])/Fz
        dlogp=np.eye(2)+np.outer(a,dz)
        nt=1/np.sum(x/n0)
        dD=np.sum(np.outer(dx/n0,dz)-(x*slope/n0**2)[:,None]*dlogp,axis=0)
        J=np.outer(x,-nt**2*dD)+nt*np.outer(dx,dz)
        residual_relative=float(abs(psi[0]-psi[1])/max(psi))
        if residual_relative>1e-10:raise RuntimeError('Spreading pressure closure failed')
        return {'n':nt*x,'J':J,'P0':np.exp(logp),'x':x,
                'relative_spreading_residual':residual_relative}

    def __call__(self,f):return self.q(f)
    def q(self,f):return self._solve(*np.asarray(f,dtype=float))['n'].copy()
    def jac(self,f):return self._solve(*np.asarray(f,dtype=float))['J'].copy()
    def diagnostics(self,f):return self._solve(*np.asarray(f,dtype=float)).copy()
    def henry(self):return np.array([p.henry() for p in self.pure])
