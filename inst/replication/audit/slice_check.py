"""Finite-dimensional Gaussian checks for the untruncated change of variables and tilt in Lemma 8."""
import numpy as np
from numpy.linalg import det, inv
from numpy.polynomial.hermite_e import hermegauss
q,w=hermegauss(65)
w=w/np.sqrt(2*np.pi)
rng=np.random.default_rng(20261229)
errors={}
def chk(tag,v1,v2):
    d=np.max(np.abs(v1-v2))
    errors.setdefault(tag,[0,0])
    errors[tag][0]+=1
    errors[tag][1]=max(errors[tag][1],d)
    assert d<1e-9,(tag,v1,v2)
for r in (-.31,-.2,.04,.25,.39):
    B=np.array([[1.,r],[r,1.]])
    for t in [0.,.25,.85,1.]:
        for scale in [.6,1.,2.]:
            cov=scale*inv(B)
            e=rng.normal(size=2)*.2
            mu=-inv(B)@e
            C=B/scale-t*(B-np.eye(2))/scale
            tilt_mean=-inv(C)@e/scale
            b=np.stack(np.meshgrid(q,q),axis=-1).reshape(-1,2)@np.linalg.cholesky(cov).T+mu
            W=np.outer(w,w).ravel()
            z=b@B+e
            detB=det(B)
            d_beta=1/(2*np.pi*np.sqrt(det(cov)))*np.exp(-((b-mu)@inv(cov)*(b-mu)).sum(1)/2)
            d_y=1/(2*np.pi*scale*np.sqrt(detB))*np.exp(-(z@inv(B)*z).sum(1)/2/scale)
            chk('change of variables',detB*d_y,d_beta)
            fac=np.exp(t*r*b[:,0]*b[:,1]/scale)
            Z=W@fac
            target=np.sqrt(detB/det(scale*C))*np.exp((tilt_mean@C@tilt_mean-mu@inv(cov)@mu)/2)
            chk('normalizer',Z,target)
            Q=W*fac/Z
            chk('tilted first moment',Q@b,tilt_mean)
            chk('tilted covariance',((b-tilt_mean).T*Q)@(b-tilt_mean),inv(C))
for k,v in errors.items():
    print(k, v[0], 'checks, max abs diff %.3g'%v[1])
