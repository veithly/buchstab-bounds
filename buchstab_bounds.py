"""Rigorous fixed-point enclosures for the nonnegative Buchstab terms."""

from operator import index


def term_bounds(max_index, *, panels=256, bits=48):
    """Return (scale, table): table[k-1][j] bounds J_k(j/panels).

    J_1(u)=1 for u>=1 and zero below. For k>=2, J_k(u) is zero
    below k, and is the integral of J_{k-1}(v)/v over [k-1,u-1].
    A bound pair (L,U) means L/scale <= J_k <= U/scale.
    """
    n,p,b=map(index,(max_index,panels,bits))
    if p<1 or n<p or b<1:
        raise ValueError("need panels>=1, max_index>=panels and bits>=1")
    S=1<<b
    out=[tuple((S,S) if j>=p else (0,0) for j in range(n+1))]
    for k in range(2,n//p+1):
        prev=out[-1]
        row=[(0,0)]*(k*p+1)
        lo=hi=0
        for t in range(k*p,n):
            v=t-p
            # The integration panel is [v/p, (v+1)/p]. Its width cancels p.
            # J_(k-1) is increasing, and 1/v as a function of v decreases.
            lo += prev[v][0]//(v+1)
            hi += (prev[v+1][1]+v-1)//v
            row.append((lo,hi))
        out.append(tuple(row))
    return S, tuple(out)


def omega_bounds(j, *, panels=256, bits=48):
    """Return exact integer fractions enclosing omega(j/panels)."""
    j,panels=map(index,(j,panels))
    scale,rows=term_bounds(j,panels=panels,bits=bits)
    return ((panels*sum(row[j][0] for row in rows),scale*j),
            (panels*sum(row[j][1] for row in rows),scale*j))
