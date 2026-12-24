# Directed decimal printing of arb balls (rounded outward, never inward).
from flint import arb


def dec_up(x, nd):
    """Decimal string >= every point of the ball x, with nd decimals."""
    y = (x.upper() * 10 ** nd).upper().ceil()
    n = y.unique_fmpz()
    assert n is not None
    return _fmt(int(n), nd)


def dec_down(x, nd):
    """Decimal string <= every point of the ball x, with nd decimals."""
    y = (x.lower() * 10 ** nd).lower().floor()
    n = y.unique_fmpz()
    assert n is not None
    return _fmt(int(n), nd)


def _fmt(n, nd):
    sgn = "-" if n < 0 else ""
    n = abs(n)
    return "%s%d.%0*d" % (sgn, n // 10 ** nd, nd, n % 10 ** nd)
