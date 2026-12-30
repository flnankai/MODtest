"""Revision 31. Exact finite identities only. No random draws or study inputs."""
import sympy as s
from math import comb
N, q, v = s.symbols("N q v", positive=True)
a,b=s.symbols('a b',real=True)
# N denotes n-1. Z is the sum of N binary entries with empirical mean b.
Z=N*b
off=Z*(1-q)**2+(N-Z)*q**2
assert s.expand(off-N*b*(1-b)-N*(b-q)**2)==0
# Orthogonality to the constant vector and to the coordinate at the center.
assert s.expand(Z*(1-b)-(N-Z)*b)==0
assert s.expand((a**2-2*a+1)-(a-1)**2)==0
print("Lemma 2. Centering and squared-error decomposition passed.")
x,r=s.symbols('x r',real=True,positive=True)
# At x_alpha the leading log CDF is -r, with r = -log(1-alpha).
g=-s.exp(-x/2)/s.sqrt(s.pi)
assert s.simplify(g.subs(x,-s.log(s.pi)-2*s.log(r))+r)==0
assert s.simplify(s.diff(g,x)+g/2)==0
print("Corollary 2. Inversion and derivative of the limiting log CDF passed.")
R=s.Matrix(2,2,s.symbols('r:4'))
B=s.eye(2).row_join(R).col_join(R.T.row_join(s.eye(2)))
assert s.expand(B.det()-(s.eye(2)-R.T*R).det())==0
assert s.simplify(s.diff(-s.log(1-x)-x/(1-x),x)+x/(1-x)**2)==0
print("Lemma 7. Schur determinant and scalar remainder sign passed.")
m,C,c=s.symbols('m C c',positive=True)
assert s.simplify(s.sqrt(C/m*(m*c**2/(4*C)))-c/2)==0
assert s.simplify(m**(-s.Rational(1,2))*m**(-1)*m**(-s.Rational(1,2))-m**(-2))==0
print("Lemmas 8 and 9. Row-count lower bound and powers of m passed.")
assert 2+2*7+4-40 == -20
assert 2+40-50==-8
for d in range(1,33):
    assert sum(comb(d+j-1,j) for j in range(8))==comb(d+7,7)
    X=s.symbols("t")
    h=sum(X**i/s.factorial(i) for i in range(9))
    assert s.series(h**d-s.exp(d*X),X,0,9).removeO().expand()==0
print("Theorem 5. Derivative counts and all Taylor coefficients through degree eight passed.")
