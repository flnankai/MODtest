"""Verify the empirical-quantile jump bound on small intersecting edge families."""
from itertools import combinations

def check(n):
    edges=list(combinations(range(n), 2))
    N=len(edges)
    families=tests=max_tie=0
    def visit(chosen, available):
        nonlocal families, tests, max_tie
        if chosen:
            m=len(chosen)
            families+=1
            max_tie=max(max_tie,m)
            for smaller in range(N-m+1):
                for rank in range(smaller+1,smaller+m+1):
                    # Rank is in this tie block. smaller+m is the observed
                    # number of connected edges at the pooled quantile.
                    assert 0 <= smaller + m - rank <= 2*n-4
                    assert all(any(v in chosen[0] for v in edge) for edge in chosen)
                    tests+=1
        while available:
            edge=available.pop()
            visit(chosen+[edge],[p for p in available if p[0] in edge or p[1] in edge])
    visit([],edges)
    assert max_tie==max(n-1,3) if n>=3 else max_tie==1
    return n, families, tests, max_tie

if __name__=='__main__':
    result=[check(n) for n in range(2,11)]
    print('vertices, intersecting families, rank checks, largest tie')
    for r in result:
        print(*r)
    print('total',sum(r[1] for r in result),sum(r[2] for r in result))
