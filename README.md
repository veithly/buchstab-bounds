# Buchstab bounds

Small dependency-free Python code for exact rational enclosures of
Buchstab's function on a rational grid. There are no floating-point
rounding assumptions in the enclosure.

```python
from fractions import Fraction
from buchstab_bounds import omega_bounds

lower, upper = omega_bounds(8*256, panels=256)
assert Fraction(*lower) <= Fraction(*upper)
```

For u >= 1 write u*omega(u) as the sum of nonnegative terms J_k(u).
The initial term J_1 is 1 on this domain, and J_k, for k >= 2,
is zero for u <= k and integrates J_(k-1)(v)/v from k-1 to u-1
above the threshold. This follows from the usual Buchstab delay
equation. To bound each panel, use monotonicity of the preceding
term and the two endpoints of the decreasing function 1/v, with
integer floor or ceiling rounding in the indicated direction.

The table covers every grid point through max_index, using one
row per supported term. Increase panels for finer integration
and bits for smaller accumulation of integer rounding. The
endpoint of the returned pair is a rational numerator/denominator.

Run `python3 -m unittest -v`. MIT licensed.
