"""Checks for Section S.3.2, using independent test matrices. Requires NumPy."""
import numpy as np


def invroot(A):
    l, V = np.linalg.eigh(A)
    return (V / np.sqrt(l)) @ V.T


def check():
    rng = np.random.default_rng(20261225)
    err = {}
    def match(name, lhs, rhs):
        diff = np.max(np.abs(lhs-rhs))
        err[name] = max(err.get(name, 0.), diff)
        assert diff < 1.e-9, (name, diff)
    count=0
    for m in (9,18,39):
        for d in (1,2,3):
            for p in (1,4,11):
                for _ in range(4):
                    count+=1
                    bases=[]
                    for __ in range(2):
                        W=rng.normal(size=(m,d))
                        U0=W@invroot(W.T@W)
                        H=U0@U0.T
                        P=np.eye(m)-H
                        h=np.diag(H)
                        D=np.diag(np.sqrt(1-h))
                        E=np.linalg.solve(D,P)
                        A=E+D@H
                        U=D@U0@invroot(U0.T@D@D@U0)
                        bases.append(U)
                        match('U orthonormal',U.T@U,np.eye(d))
                        match('leverage covariance',E@E.T,np.linalg.solve(D,np.linalg.solve(D,P).T))
                        match('unit variances',np.diag(E@E.T),np.ones(m))
                        match('factorization',(np.eye(m)-U@U.T)@A,E)
                        match('squared perturbation',np.linalg.norm(A-np.eye(m))**2, np.sum((1+h)*(1-np.sqrt(1-h))**2))
                    U,V=bases
                    T=np.column_stack(bases)
                    R=U.T@V
                    B=T.T@T
                    Bi=np.linalg.inv(B)
                    match('Jacobian',np.linalg.det(np.block([[np.eye(m),T],[T.T,np.zeros_like(B)]])),np.linalg.det(B))
                    C1=U@Bi[:d,:]@T.T
                    C2=V@Bi[d:,:]@T.T
                    match('mixed trace',np.sum(C1*C2),np.trace(R@Bi[d:,:d]))
                    X=rng.normal(size=(m,p))
                    e=rng.normal(size=(2*d,p))
                    bd=Bi@(T.T@X-e)
                    a=U@bd[:d]; b=V@bd[d:]
                    Y=X-a-b
                    match('affine slice',T.T@Y,e)
                    ell=lambda x:-.5*np.sum(x*x)
                    diff=ell(X-a)+ell(X-b)-ell(X)-ell(Y)
                    match('mixed log difference, Gaussian',diff,np.sum(bd[:d]*(R@bd[d:])))
                    match('b derivative, Gaussian',U.T@(-(X-b)+X),R@bd[d:])
                    match('d derivative, Gaussian',V.T@(-(X-a)+X),R.T@bd[:d])
    print('pairs of designs',count)
    for name,delta in err.items():
        print(f'{name}: {delta:.3e}')
    print('all tests passed')
if __name__=='__main__':
    check()
