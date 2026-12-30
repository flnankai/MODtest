"""Independent algebra checks for Lemmas 7-9. No testing simulations."""
import numpy as np
from numpy.polynomial.hermite_e import hermegauss
u,w = hermegauss(80)
w /= np.sqrt(2*np.pi)
err={}
def check(name,x,y):
    z=np.max(np.abs(np.array(x)-np.array(y)))
    if name not in err: err[name]=[0,0.]
    err[name][0]+=1
    err[name][1]=max(err[name][1],z)
    assert z<2e-8,(name,z)

# X standard normal, ell(x) = -|x|^2/2 + k cos(t'x)+constant.
# The following are checks on the differential identities only.
k=.41
for p in [1,3,8,25]:
  for t in [.2,.9,1.8,2.4]:
   for a in [.85,1.,1.13]:
    for b in [-.6,.05,.81]:
     # t is the norm of the frequency, b=t'z.
     trH=-p-k*t*t*np.cos(a*t*u-b)
     factor=k*t**4*np.exp(-.5*(a*t)**2)*np.cos(b)
     check('variance derivative',w@(trH*(1-u*u))/a,-a*factor)
     check('Laplacian of trace',w@(trH*(u*u-1))/(a*a),factor)
     # Evaluate before Gaussian smoothing and compare with expansion in variance.
     lam=.018
     M0=-p-k*t*t*np.exp(-.5*(a*t)**2)*np.cos(b)
     Mlam=w@(-p-k*t*t*np.exp(-.5*(a*t)**2)*np.cos(b+t*np.sqrt(lam)*u))
     check('heat-semigroup derivative', Mlam-M0,k*t*t*np.exp(-.5*(a*t)**2)*np.cos(b)*(-np.expm1(-.5*lam*t*t)))
rng=np.random.default_rng(261218)
for m,d,p in [(19,2,1),(31,3,2),(38,4,5)]:
 for s in range(9):
  Q=np.linalg.qr(rng.normal(size=(m,2*d)))[0]
  U=Q[:,:d]
  c=rng.uniform(-.28,.28,d)
  V=U*c+Q[:,d:]*np.sqrt(1-c*c)
  T=np.column_stack((U,V))
  B=T.T@T
  R=U.T@V
  # X ~ standard Gaussian: conditional law on the affine section has covariance P.
  P=np.eye(m)-T@np.linalg.solve(B,T.T)
  check('slice covariance annihilates T',P@T,0.)
  check('slice covariance idempotence',P@P,P)
  Roff=B-np.eye(2*d)
  v=rng.normal(size=(2*d,p)); h=rng.normal(size=v.shape)
  e=rng.normal(size=v.shape)*.01
  X=P@rng.normal(size=(m,p))+T@np.linalg.solve(B,e+B@v)
  Y=X-T@v
  def mixed(v):
     x=Y+T@v; a=U@v[:d]; b=V@v[d:]
     def ell(x): return -.5*np.sum(x*x)+k*np.cos(x).sum()
     return ell(x-a)+ell(x-b)-ell(x)-ell(x-a-b)
  def score(x):return -x-k*np.sin(x)
  g=np.vstack([U.T@(score(X-V@v[d:])-score(X)),V.T@(score(X-U@v[:d])-score(X))])
  eps=2e-4
  der=(mixed(v-2*eps*h)-8*mixed(v-eps*h)+8*mixed(v+eps*h)-mixed(v+2*eps*h))/(12*eps)
  check('nonquadratic affine gradient',der,(g*h).sum())
  for t in (0.,.2,.6,1.):
   # Gaussian log density on coefficients, with mixed shift.
   def logpi(x):
    return -.5*((T@x+T@np.linalg.solve(B,e))**2).sum()+t*np.sum((U@x[:d])*(V@x[d:]))
   val=2*logpi(v)-logpi(v+h)-logpi(v-h)
   H=B-t*Roff
   check('marginal curvature',val,(h*(H@h)).sum())
   assert np.linalg.eigvalsh(H)[0] >=1-np.linalg.norm(R,2)-1e-12
for name,(n,x) in err.items():print(f'{name} | {n} checks | max absolute discrepancy {x:.3e}')
print('All checks passed. These numerical identities do not establish asymptotic rates.')
