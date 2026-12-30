"""Setting II. Paired leverage-adjusted OLS simulation for Tables 4, S.6, S.7 and S.8."""
from mod_size import np,group_sizes,construct,B
from scipy.special import ndtr,ndtri
from mod_power import decide
from ca_mod import score
import math
PARAM={2:[0,2000,800,45000],6:[0,1800,750,30000]}
SETTINGS=[(k,n,p,c) for k,n in [(2,150),(2,300),(6,600),(6,900)]
          for p in (25,50,100,200) for c in range(4)]
HEADER='K n p case rep threshold MOD constant_rows MOD_reject algorithm simulated hits proposals CA_MOD m CA_finite_reject CA_Gumbel_reject'.split()
def sample(d,r):
    k,n,p,c=d
    rng=np.random.default_rng([261224052,*d,r])
    W=rng.standard_normal((n,2))
    E=rng.standard_normal((n,p))
    z=E[n//3 if k==2 else n//2:]
    a=PARAM[k][c]/1000.
    if c==1:z+=a/math.sqrt(p)
    if c==2:z+=math.sqrt(a/math.sqrt(p))*rng.standard_normal((len(z),1))
    if c==3:z*=np.sqrt((a-2.)/rng.chisquare(a,(len(z),1)))
    return W,E
def ols(W,E,sizes):
    X=E+W.sum(axis=1,keepdims=True)
    i=0
    for m in sizes:
        V=W[i:i+m];Y=X[i:i+m]
        Y-=V@np.linalg.solve(V.T@V,V.T@Y)
        i+=m
    return X
def leverage(V):
    """Diagonal of the group hat matrix for the two-column design."""
    h=((V@np.linalg.inv(V.T@V))*V).sum(1)
    if not (np.isfinite(h).all() and h.min()>=0. and h.max()<1.
            and abs(h.sum()-V.shape[1])<1.e-10):
        raise ArithmeticError("Invalid group leverages")
    return h
def residuals(W,E,sizes):
    """Rescale each fitted row before pooling and computing distances."""
    if sum(sizes)!=len(W) or len(W)!=len(E) or any(m<2 for m in sizes):
        raise ValueError("Invalid group sizes or row counts")
    if not (np.isfinite(W).all() and np.isfinite(E).all()):
        raise ValueError("The regression inputs must be finite")
    # Section 3 defines a pooled fallback if any group is singular or has unit leverage.
    x=np.empty_like(E,dtype=float)
    start=0
    for m in sizes:
        s=slice(start,start+m)
        V=W[s]
        if m<=V.shape[1] or np.linalg.matrix_rank(V)<V.shape[1]:
            return np.zeros_like(x)
        # A leverage equals one iff deleting that row decreases the rank.
        Q=np.linalg.qr(V,mode='reduced')[0]
        close=np.flatnonzero((Q*Q).sum(axis=1)>=1.-1.e-10)
        for i in close:
            if np.linalg.matrix_rank(np.delete(V,i,axis=0))<V.shape[1]:
                return np.zeros_like(x)
        if close.size:
            # The row norms of the orthogonal complement give sqrt(1-h_ii)
            # without subtracting two nearly equal numbers. The fitted part cancels.
            N=np.linalg.qr(V,mode='complete')[0][:,V.shape[1]:]
            x[s]=(N/np.linalg.norm(N,axis=1)[:,None])@(N.T@E[s])
        else:
            x[s]=ols(V,E[s],[m])/np.sqrt(1.-leverage(V)[:,None])
        start+=m
    return x
def one(d,r,sizes,ix):
    X=residuals(*sample(d,r),sizes)
    D=X@X.T
    v=D.diagonal().copy();D*=-2;D+=v[:,None];D+=v[None,:]
    rank=(len(ix[0])-1)//2
    e=D[ix];e.partition(rank);th=e[rank]
    A=np.tril(D<=th,-1);A|=A.T
    assert A.sum()>=2*(rank+1)  # all edges tied at the selected rank are included
    key=D.mean(axis=1)
    ties=np.random.default_rng([261224053,*d,r]).standard_normal(len(A))
    ca,m,cf,cg,zeros=score(A.astype(float),sizes,key,ties)
    t,b,keep=construct(A,sizes)
    assert zeros==len(A)-keep.sum()
    ans=decide(t,b,keep,sizes,[261224054,*d,r])
    return (*d,r,math.sqrt(th),t,zeros,*ans,ca,m,cf,cg)

CUT = (B + 1) // 20
ALPHA = 0.05


def check(row):
    """Reconstruct each rejection from the recorded statistic or draw counts."""
    if len(row) != len(HEADER):
        raise ValueError("incorrect trial column count")
    k, n, p, case, rep = map(int, row[:5])
    threshold, mod = map(float, row[5:7])
    zeros, reject = map(int, row[7:9])
    method = row[9]
    used, hits, proposals = map(int, row[10:13])
    ca = float(row[13])
    m, cf, cg = map(int, row[14:])
    if not all(map(math.isfinite, (threshold, mod, ca))) or threshold < 0 or min(mod, ca) < 0:
        raise ValueError("invalid threshold or test statistic")
    if not (0 <= zeros <= n and 0 <= proposals <= B):
        raise ValueError("invalid constant-row or proposal count")
    active = n - zeros
    cap = 2 * ndtr(-math.sqrt(mod)) * active
    if not active:
        valid = (method, mod, used, hits, proposals) == ("constant", 0, 0, B, 0)
    elif cap <= .14 and proposals < CUT:
        valid = (method, used, hits) == ("bound", 0, -1)
    else:
        direct = cap > .14
        limit = B if direct else proposals
        valid = (method == ("direct" if direct else "thinned")
                 and (not direct or proposals == 0)
                 and 0 <= hits <= used <= limit
                 and (used == limit or (hits >= CUT and used % 256 == 0)))
    if not valid or reject != int(hits < CUT):
        raise ValueError("inconsistent MOD decision or Gaussian draw counts")
    L = math.log(n)
    blocks = math.ceil(n / math.ceil(k * L))
    if not (0 < m < n and blocks <= n - m <= k * blocks):
        raise ValueError("invalid number of CA-MOD contrasts")
    finite = ndtri(-.5 * math.expm1(math.log1p(-ALPHA) / m)) ** 2
    gumbel = 2 * L - math.log(L) - math.log(math.pi) - 2 * math.log(-math.log1p(-ALPHA))
    if (cf, cg) != (int(ca > finite), int(ca > gumbel)):
        raise ValueError("inconsistent CA-MOD decision")
    return (k, n, p, case), rep, (reject, cf, cg)


