"""Exact algebra checks for selected identities used in the revision 30 proofs.
Run with Python 3 and SymPy. No datasets, random sampling or test outputs.
"""
import sympy as sy
from math import comb, factorial
from itertools import product

def equal(x, y):
    assert sy.simplify(x-y)==0, (x,y)

def zero_matrix(a):
    for x in a:
        equal(x,0)

n,k = sy.symbols("n k", positive=True)
N = n-1
A = 1/(k-1)+1/(n-k)
pi = k/n
frac = (k-1)/N
equal(A*N*frac*(1-frac),1)
equal(N*A*pi*(1-pi)/(1+1/n),pi*(1-pi)/((1+1/n)*frac*(1-frac)))
equal((1+1/n)*(n-2)/(n-1),1-2/(n*(n-1)))
print('Theorem 1. Score scaling and hypergeometric variance ratio passed.')

# The absolute cross product of two Helmert rows multiplied by the
# square root of j(j-1)l(l-1) is the integer 2(j-1) for 2 <= j < l.
count=0
for l in range(3,101):
    vl = [-1]*(l-1)+[l-1]
    for j in range(2,l):
        vj = [-1]*(j-1)+[j-1]
        assert sum(a*b for a,b in zip(vj,vl)) == 0
        assert sum(abs(a*b) for a,b in zip(vj,vl)) == 2*(j-1)
        assert (2*(j-1))**2 <= 4*j*(j-1)
        count+=1
print('Theorem 3. Absolute row products passed for',count,'Helmert pairs.')

# At any point the needed derivatives are determined by the quadratic jet.
a,t,y1,y2,b1,b2,x1,x2 = sy.symbols('a t y1 y2 b1 b2 x1 x2', real=True)
s=1-a*t
c0,c1,c2,c11,c12,c22=sy.symbols('c0 c1 c2 c11 c12 c22')
f=c0+c1*x1+c2*x2+c11*x1**2+c12*x1*x2+c22*x2**2
path={x1:(y1+t*b1)/s,x2:(y2+t*b2)/s}
density=f.subs(path)/s**2
div=sy.diff((a*x1+b1)*f,x1)+sy.diff((a*x2+b2)*f,x2)
equal(s**3*sy.diff(density,t),div.subs(path))
for i,x in enumerate([x1,x2]):
    for j,z in enumerate([x1,x2]):
        equal(s**4*sy.diff(density,[y1,y2][i],[y1,y2][j]),sy.diff(f,x,z).subs(path))
u=sy.symbols('u', real=True)
equal(sy.diff(sy.log(1-u)+u/(1-u),u),u/(1-u)**2)
print('Lemma 7. Density Jacobian, all second derivatives and determinant sign identity passed.')

# Non-diagonal covariance and a nonsymmetric overlap, all rational.
Q=sy.Rational
R=sy.Matrix([[Q(1,9),-Q(1,7)],[Q(1,11),Q(1,10)]])
B=sy.eye(2).row_join(R).col_join(R.T.row_join(sy.eye(2)))
Sigma=sy.Matrix([[Q(7,3),Q(4,5)],[Q(4,5),Q(5,3)]])
S=sy.kronecker_product(B,Sigma)
Bp=sy.kronecker_product(B,sy.eye(2))
C=S.inv()*Bp
zero_matrix(C.T*S-Bp)
zero_matrix(C.T*S*C-Bp*C-C.T*Bp+sy.kronecker_product(B,Sigma.inv()))
equal(sy.trace(R*B.inv()[2:,:2]),-sy.trace(R*(sy.eye(2)-R.T*R).inv()*R.T))
print('Lemmas 7 and 8. Block inverse identity and both affine cancellations passed.')

# For one row, retaining the mixed shift before differentiating.
x,a,b=sy.symbols('x a b', real=True)
l=sy.Function('l')
d=l(x-a)+l(x-b)-l(x)-l(x-a-b)
equal(sy.diff(d,a)+sy.diff(d,x),sy.diff(l(x-b)-l(x),x))
equal(sy.diff(d,b)+sy.diff(d,x),sy.diff(l(x-a)-l(x),x))
equal(sy.diff(d,a,b),-sy.diff(l(x-a-b),x,2))
print('Lemmas 8 and 9. Partial, mixed and section derivatives passed.')

# Full rank deterministic matrices used solely for the projection identities. No data or random numbers.
for m in range(4,16):
    W=sy.Matrix([[1,i,i*i] for i in range(m)])
    H=W*(W.T*W).inv()*W.T
    P=sy.eye(m)-H
    zero_matrix(P**2-P)
    for i in range(m):
        assert H[i,i]<1
        equal(sum(j*j for j in P.row(i))/(1-H[i,i]),1)
for D in range(1,6):
    for j in range(9):
        assert sum(sy.Rational(1,sy.prod(factorial(v) for v in nu))
                   for nu in product(range(j+1),repeat=D) if sum(nu)==j)==sy.Rational(D**j,factorial(j))
    assert sum(comb(D+j-1,j) for j in range(8))==comb(D+7,7)
print('Theorem 5. Row normalization, multi-index count and Taylor coefficients passed.')
