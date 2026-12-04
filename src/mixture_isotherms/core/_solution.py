"""Binary IAST and segregated IAST routes with analytic log-fugacity Jacobians.

Inputs/outputs use the caller's consistent pressure and molar-loading units.
Pure parameter conventions: L[q,b], DSL[q1,b1,q2,b2], S[q,b,s] with
(b*f)**s, T[q,b,t]. No fitting or site-selection decision is performed here.
"""
from functools import lru_cache
import math
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq, root, least_squares
from scipy.special import expit, hyp2f1, digamma


class RouteDomainError(ValueError):
    """Input or numerical state is outside the implemented route's domain."""


def _fugacity(f):
    f = np.asarray(f, dtype=float)
    if f.shape != (2,) or not np.isfinite(f).all() or (f < 0).any():
        raise RouteDomainError('Expected two finite, nonnegative fugacities.')
    return f


class PureIsotherm:
    """Pure loading, d loading/d ln f, and integral(loading d ln f)."""
    def __init__(self, family, parameters):
        self.family = str(family)
        self.parameters = np.array(parameters, dtype=float, copy=True)
        length = {'L':2, 'DSL':4, 'S':3, 'T':3}.get(self.family)
        if self.parameters.shape != (length,) or not np.isfinite(self.parameters).all() or (self.parameters <= 0).any():
            raise RouteDomainError(f'Invalid positive parameters for {family}.')
        self.parameters.setflags(write=False)
        if self.family == 'DSL':
            # Site capacities and ln(affinities), computed once for the many calls of evaluate_log.
            self._capacities = self.parameters[[0,2]]
            self._log_affinities = np.log(self.parameters[[1,3]])

    def evaluate_log(self, logf):
        p = self.parameters
        if logf == -np.inf:
            return 0., 0., 0.
        if not np.isfinite(logf):
            raise RouteDomainError('Pure log fugacity must be finite or -infinity.')
        if self.family == 'DSL':
            capacities = self._capacities
            u = self._log_affinities + logf
            theta = expit(u)
            n = float((capacities*theta).sum())
            slope = float((capacities*theta*expit(-u)).sum())
            psi = float((capacities*np.logaddexp(0.,u)).sum())
            return n, slope, psi
        q,b = p[:2]
        logu = math.log(b)+logf
        if self.family == 'L':
            theta = float(expit(logu))
            return q*theta, q*theta*float(expit(-logu)), q*float(np.logaddexp(0.,logu))
        exponent = p[2]
        z = exponent*logu
        if self.family == 'S':
            theta = float(expit(z))
            return q*theta, exponent*q*theta*float(expit(-z)), q/exponent*float(np.logaddexp(0.,z))
        # Toth: theta=(b*f)^t/[1+(b*f)^t], n=q*theta^(1/t).
        a = 1/exponent
        logtheta = -float(np.logaddexp(0.,-z))
        logeps = -float(np.logaddexp(0.,z))
        n = q*math.exp(a*logtheta)
        slope = n*float(expit(-z))
        # Integral after theta substitution. Away from theta=1 use 2F1;
        # close to 1 remove the logarithmic singularity analytically.
        eps = math.exp(logeps)
        if eps*max(1.,a) < .1:
            tail = 0.
            coefficient = 1.
            power = 1.
            for k in range(1,201):
                coefficient *= -(a-k)/k
                power *= eps
                term = coefficient*power/k
                tail += term
                if abs(term) <= 2e-16*max(1.,abs(tail)):
                    break
            psi = q/exponent*(-logeps - np.euler_gamma - float(digamma(a)) - tail)
        else:
            theta = math.exp(logtheta)
            psi = n*float(hyp2f1(1.,a,a+1.,theta))
        if not np.isfinite(psi) or psi <= 0:
            # Independent-coordinate fallback. Lower-tail upper bound is
            # q*exp(lower), since Toth n <= q*b*f.
            lower = min(logu-60., -60.)
            value,error = quad(lambda u: math.exp(-float(np.logaddexp(0.,-exponent*u))/exponent),
                               lower,logu,epsabs=0.,epsrel=3e-12,limit=250)
            psi = q*value
        return float(n),float(slope),float(psi)

    def loading(self,f):
        if f < 0: raise RouteDomainError('Negative pure-component fugacity.')
        return self.evaluate_log(-np.inf if f == 0 else math.log(f))[0]

    def spreading_pressure(self,f):
        if f < 0: raise RouteDomainError('Negative pure-component fugacity.')
        return self.evaluate_log(-np.inf if f == 0 else math.log(f))[2]


class IASTModel:
    """Binary equal-spreading-pressure solution in adsorbed-logit coordinates.

    Pure objects implement evaluate_log(logf)->(n,dn/dlnf,psi). The latter
    interface also permits an independently checked finite-MPD pure evaluator.
    """
    def __init__(self,pure,metadata=None):
        if len(pure) != 2: raise ValueError('This implementation is binary.')
        self.pure = tuple(pure)
        self.metadata = {'form_id':16,'analytical_reciprocal':True,
                         'construction':'IAST','domain':'finite f_i>=0; positive monotone pure functions',
                         'derivative_coordinate':'ln fugacity, other fugacity fixed',
                         'pure_axis_P0_convention':'absent component P0 is NaN; vacuum is [NaN,NaN]',
                         'solver':'bracketed adsorbed-logit root; analytic symmetric PSD Jacobian'}
        self.metadata.update(metadata or {})

    @lru_cache(maxsize=512)
    def _solve(self,f1,f2):
        f=np.array([f1,f2])
        if np.count_nonzero(f) < 2:
            n=np.zeros(2); J=np.zeros((2,2)); P0=np.full(2,np.nan);x=np.zeros(2);psi=0.
            if f.sum()>0:
                i=int(np.argmax(f));n[i],J[i,i],psi=self.pure[i].evaluate_log(math.log(f[i]));P0[i]=f[i];x[i]=1.
            return {'n':n,'J':J,'P0':P0,'x':x,'psi':psi,'relative_spreading_residual':0.}
        logf=np.log(f)
        def evaluate_z(z):
            logx=np.array([-np.logaddexp(0.,-z),-np.logaddexp(0.,z)])
            logp=logf-logx
            vals=np.array([p.evaluate_log(v) for p,v in zip(self.pure,logp)])
            return logx,logp,vals
        def residual(z):
            vals=evaluate_z(z)[2]
            return vals[0,2]-vals[1,2]
        z0=float(logf[0]-logf[1]); width=8.
        for _ in range(12):
            lo,hi=z0-width,z0+width
            if residual(lo)>=0 and residual(hi)<=0: break
            width*=2
        else: raise RouteDomainError('IAST could not bracket an adsorbed composition.')
        z=brentq(residual,lo,hi,xtol=2e-13,rtol=2e-14,maxiter=150)
        for _ in range(2):
            logx,logp,vals=evaluate_z(z);x=np.exp(logx)
            derivative=-(x[1]*vals[0,0]+x[0]*vals[1,0])
            zn=z-(vals[0,2]-vals[1,2])/derivative
            if not lo<=zn<=hi: break
            z=zn
        logx,logp,vals=evaluate_z(z);x=np.exp(logx)
        n0,slope,potential=vals.T
        if (n0<=0).any() or not np.isfinite(vals).all():
            raise RouteDomainError('Unrepresentable pure state in IAST.')
        nt=1./float(np.sum(x/n0));n=nt*x
        r=nt/n0
        eta=slope/n0
        v=np.array([r[1],-r[0]])
        # Equivalent to SI Eq r14-jac, but manifestly symmetric PSD.
        J=nt*(x[0]*x[1]*np.outer(v,v)+float(np.sum(x*r*r*eta))*np.outer(x,x))
        residual_relative=abs(potential[0]-potential[1])/max(abs(potential).max(),1e-300)
        if residual_relative>2e-10: raise RouteDomainError('IAST spreading-pressure closure failed.')
        with np.errstate(over='ignore'): P0=np.exp(logp)
        return {'n':n,'J':J,'P0':P0,'x':x,'psi':float(potential.mean()),
                'relative_spreading_residual':float(residual_relative)}

    def state(self,f):
        f=_fugacity(f);out=self._solve(float(f[0]),float(f[1]))
        return {k:v.copy() if isinstance(v,np.ndarray) else v for k,v in out.items()}
    def __call__(self,f): return self.state(f)['n']
    def jac(self,f): return self.state(f)['J']
    def P0(self,f): return self.state(f)['P0']
    def potential(self,f): return self.state(f)['psi']


class DampedWilsonRAST:
    """Talu/Myers (1988), Eq.23--24, with the Wilson excess Gibbs energy.

    gE/(RT)=(1-exp(-c*psi))*gWilson/(RT); psi has molar-loading units.
    Parameters are [Lambda12,Lambda21,c]. The parameter c has inverse-loading
    units. This factory does not fit them. Binary equilibrium and local
    stability are checked; finite multistart branch checks are exposed
    separately and are not a proof of global uniqueness.
    """
    def __init__(self,pure,parameters,metadata=None):
        self.parameters=np.asarray(parameters,float).copy()
        if self.parameters.shape!=(3,) or not np.isfinite(self.parameters).all() or (self.parameters<=0).any():
            raise RouteDomainError('Wilson Lambda12,Lambda21,c must be finite and positive.')
        self.parameters.setflags(write=False)
        self.pure=tuple(pure)
        self.ideal=IASTModel(pure)
        self.metadata={'form_id':18,'construction':'RAST: spreading-pressure-damped Wilson',
                       'parameters':self.parameters.tolist(),'parameter_order':['Lambda12','Lambda21','c'],
                       'c_units':'inverse of the molar-loading unit; kg/mol when n is mol/kg',
                       'source':'Talu and Myers, AIChE J. 34 (1988), p.1891, Eq.23--24',
                       'excess_gibbs':'gE/RT = (1-exp(-c*psi))*gWilson/RT',
                       'total_loading':'1/nt=sum(x/n0)+c*exp(-c*psi)*gWilson/RT',
                       'analytical_reciprocal':True,'low_coverage_activity_limit':'gamma_i -> 1',
                       'stability':'positive 1/nt and positive-semidefinite analytic log-fugacity Hessian required',
                       'branch_scope':'IAST-seeded stable root; audit_branches is a finite multistart diagnostic, not global uniqueness proof',
                       'derivative_coordinate':'ln fugacity, other fugacity fixed',
                       'calibration':'caller must separate mixture calibration, site selection, and held-out evaluation'}
        self.metadata.update(metadata or {})

    def _wilson(self,x):
        lam12,lam21,_=self.parameters
        a=x[0]+lam12*x[1];b=x[1]+lam21*x[0]
        diff=lam12/a-lam21/b
        L=np.array([-math.log(a)+x[1]*diff,-math.log(b)-x[0]*diff])
        g=-x[0]*math.log(a)-x[1]*math.log(b)
        kw=x[1]*(lam12/a)**2+x[0]*(lam21/b)**2
        return L,g,kw

    def _liquid_activity(self, x):
        """Return liquid log activities, reduced excess free energy and curvature."""
        return self._wilson(x)

    def _ideal_limit(self):
        return np.all(self.parameters[:2] == 1.)

    def _activity_derivatives(self, x, psi):
        """ln(gamma_i), its psi derivative, d²(gE/RT)/dpsi² and mixture curvature."""
        c = self.parameters[2]
        decay = math.exp(-c*psi)
        damping = -math.expm1(-c*psi)
        activities, excess, curvature = self._liquid_activity(x)
        return (damping*activities, c*decay*activities,
                -c*c*decay*excess, decay+damping*curvature)

    def _equations(self,u,logf,full=False):
        z,logpsi=map(float,u)
        if not np.isfinite(u).all() or not -700<logpsi<700 or abs(z)>1400:
            raise RouteDomainError('RAST iterate exceeds representable log-coordinate domain.')
        psi=math.exp(logpsi)
        logx=np.array([-np.logaddexp(0.,-z),-np.logaddexp(0.,z)]);x=np.exp(logx)
        log_gamma, log_gamma_psi, excess_psi2, K = self._activity_derivatives(x, psi)
        logp=logf-logx-log_gamma
        vals=np.array([p.evaluate_log(v) for p,v in zip(self.pure,logp)])
        n0,slope,psis=vals.T
        if not np.isfinite(vals).all() or (n0<=0).any() or (psis<=0).any():
            raise RouteDomainError('Unrepresentable pure standard state in RAST.')
        residual=np.log(psis)-logpsi
        nr=n0/psis
        jac=np.column_stack((nr*np.array([-x[1]*K,x[0]*K]),-nr*psi*log_gamma_psi-1.))
        if full:
            return dict(x=x,log_gamma=log_gamma,log_gamma_psi=log_gamma_psi,
                        excess_psi2=excess_psi2,K=float(K),psi=psi,logP0=logp,
                        n0=n0,slope=slope,
                        residual=residual,equilibrium_jacobian=jac)
        return residual,jac

    def _state_from_root(self,u,logf):
        v=self._equations(u,logf,full=True)
        if np.max(np.abs(v['residual']))>2e-10:
            raise RouteDomainError('RAST equilibrium closure did not converge.')
        x=v['x'];n0=v['n0'];a=1./n0+v['log_gamma_psi']
        D=float(x@a)
        if not np.isfinite(D) or D<=0:
            raise RouteDomainError('RAST inverse total loading is nonpositive.')
        nt=1./D;n=nt*x
        S=float(np.sum(x*v['slope']/n0**3))
        response_coefficient=S-v['excess_psi2']
        # Exact analytic implicit derivative, manifestly reciprocal.
        ar=nt*a;direction=np.array([ar[1],-ar[0]])
        J=nt*(x[0]*x[1]/v['K']*np.outer(direction,direction)
              +nt*nt*response_coefficient*np.outer(x,x))
        if not np.isfinite(J).all() or not np.isfinite(n).all() or (n<0).any():
            raise RouteDomainError('RAST loading or response is unrepresentable.')
        mineig=float(np.linalg.eigvalsh(J)[0]);scale=max(float(np.linalg.norm(J,2)),1e-300)
        if mineig < -2e-11*scale:
            raise RouteDomainError('RAST root has a negative response-Hessian eigenvalue.')
        with np.errstate(over='ignore'): P0=np.exp(v['logP0'])
        return {'n':n,'J':J,'P0':P0,'x':x,'psi':v['psi'],
                'log_gamma':v['log_gamma'],'inverse_total_loading':D,
                'inverse_total_loading_ideal_term':float(np.sum(x/n0)),
                'inverse_total_loading_excess_term':float(x @ v['log_gamma_psi']),
                'equilibrium_log_residual':float(np.max(np.abs(v['residual']))),
                'minimum_response_eigenvalue':mineig,'composition_curvature_factor':v['K'],
                'root_coordinates':np.array(u)}

    def _one_root(self,start,logf):
        def fun(u): return self._equations(u,logf)[0]
        def jac(u): return self._equations(u,logf)[1]
        try:
            sol=root(fun,start,jac=jac,method='hybr',options={'xtol':2e-11,'maxfev':150})
            # Residual and physical tests, rather than optimizer status, define convergence.
            return self._state_from_root(sol.x,logf)
        except (ValueError,OverflowError,FloatingPointError):
            pass
        # Bounded fallback changes solver coordinates only, never physical outputs.
        sol=least_squares(fun,start,jac=jac,bounds=([-1399.,-699.],[1399.,699.]),
                          xtol=2e-13,ftol=2e-13,gtol=2e-13,max_nfev=180)
        return self._state_from_root(sol.x,logf)

    @lru_cache(maxsize=512)
    def _solve(self,f1,f2):
        f=np.array([f1,f2])
        ideal=self.ideal.state(f)
        if np.count_nonzero(f)<2 or self._ideal_limit():
            log_gamma=np.zeros(2)
            if np.count_nonzero(f)==1 and not self._ideal_limit():
                # The present species is pure. The absent species is at
                # infinite dilution and can retain a non-unit activity coefficient.
                log_gamma=self._activity_derivatives(ideal['x'], ideal['psi'])[0]
            return dict(ideal,log_gamma=log_gamma,equilibrium_log_residual=0.,
                        inverse_total_loading=np.inf if ideal['n'].sum()==0 else 1/ideal['n'].sum(),
                        inverse_total_loading_excess_term=0.,
                        inverse_total_loading_ideal_term=np.inf if ideal['n'].sum()==0 else 1/ideal['n'].sum(),
                        minimum_response_eigenvalue=float(np.linalg.eigvalsh(ideal['J'])[0]),
                        composition_curvature_factor=1.)
        start=np.array([math.log(ideal['x'][0]/ideal['x'][1]),math.log(ideal['psi'])])
        logf=np.log(f)
        failures=[]
        for shift in [0.,-2.,2.,-5.,5.]:
            try:
                return self._one_root(start+np.array([0.,shift]),logf)
            except (ValueError,OverflowError,FloatingPointError) as error:
                failures.append(str(error))
        raise RouteDomainError('No converged admissible RAST root: '+'; '.join(dict.fromkeys(failures)))

    def state(self,f):
        f=_fugacity(f);out=self._solve(float(f[0]),float(f[1]))
        return {k:v.copy() if isinstance(v,np.ndarray) else v for k,v in out.items()}
    def __call__(self,f): return self.state(f)['n']
    def jac(self,f): return self.state(f)['J']
    def P0(self,f): return self.state(f)['P0']
    def potential(self,f): return self.state(f)['psi']

    def audit_branches(self,f):
        """Finite multistart diagnostic; reports rather than silently switches branches."""
        f=_fugacity(f);base=self.state(f)
        if np.count_nonzero(f)<2 or 'root_coordinates' not in base:
            return {'admissible_roots':1,'psi_values':[base['psi']],
                    'compositions':[base['x'].tolist()],
                    'loadings':[base['n'].tolist()],
                    'distinct_compositions_at_equal_psi':False,
                    'base_is_largest_psi_found':True,'attempted_starts':1,'failed_starts':0}
        seeds=[base['root_coordinates']+np.array([dz,dp]) for dz in [-5.,0.,5.] for dp in [-3.,0.,3.]]
        roots=[];failed=0
        for seed in seeds:
            try:
                result=self._one_root(seed,np.log(f))
                # Equal grand potential does not identify a phase: coexistence
                # may have equal psi and distinct adsorbed compositions.
                # Compare all three quantities so such roots remain visible.
                def same_root(other):
                    psi_match=abs(math.log(result['psi']/other['psi']))<=1e-7
                    x_match=np.max(np.abs(result['x']-other['x']))<=1e-7
                    scale=max(float(np.max(np.abs(result['n']))),float(np.max(np.abs(other['n']))),1e-300)
                    n_match=np.max(np.abs(result['n']-other['n']))<=1e-7*scale
                    return psi_match and x_match and n_match
                if not any(same_root(other) for other in roots): roots.append(result)
            except (ValueError,OverflowError,FloatingPointError): failed+=1
        roots.sort(key=lambda q:q['psi']);vals=[q['psi'] for q in roots]
        coexistence=any(abs(math.log(a['psi']/b['psi']))<=1e-7
                        and np.max(np.abs(a['x']-b['x']))>1e-7
                        for i,a in enumerate(roots) for b in roots[i+1:])
        return {'admissible_roots':len(roots),'psi_values':vals,
                'compositions':[q['x'].tolist() for q in roots],
                'loadings':[q['n'].tolist() for q in roots],
                'distinct_compositions_at_equal_psi':bool(coexistence),
                'root_deduplication':'relative psi, absolute composition, and relative loading tolerances all 1e-7',
                'base_is_largest_psi_found':not vals or base['psi']>=max(vals)*(1-1e-8),
                'attempted_starts':len(seeds),'failed_starts':failed}
