"""Evaluate the two threshold ratios by direct phase averaging and analytically.

The two experiments have the same numerical order. Their phase averages
are normalized by their own bin lengths. This checks the limiting profiles,
not the uniform physical finite-order bounds, which concern polar turns.
"""
from mpmath import mp


def averaged(v, half):
    """Integrate the square-root onset directly, splitting at the threshold."""
    lo = max(-half, -v)
    if lo >= half:
        return mp.zero
    return mp.quad(lambda u: mp.sqrt(max(mp.zero, v+u)/mp.pi), [lo, half])/half


def closed(v, half):
    def positive(x):
        return max(mp.zero, x)**mp.mpf("1.5")
    return 2*(positive(v+half)-positive(v-half))/(3*half*mp.sqrt(mp.pi))


def main():
    r = 2*mp.sqrt(3)
    # Complete elliptic integral in the parameter convention.
    T = 2*mp.ellipk(-(r-3)/(r+3))/mp.sqrt(r+3)
    radii = (mp.mpf(10), mp.mpf(30))
    shift = sum(mp.sqrt(1+4/(R-1)) for R in radii)/(2*T)
    print("T_* =", mp.nstr(T, 16), "B_R =", mp.nstr(shift, 16))
    for cut, v in (("I_e", mp.zero), ("8", shift)):
        half, one = mp.mpf("0.5"), mp.one
        for width in (half, one):
            assert abs(averaged(v, width)-closed(v, width)) < mp.mpf("1e-47")
        ratio = averaged(v, half)/averaged(v, one)
        if v == 0:
            assert mp.almosteq(ratio, 1/mp.sqrt(2))
        else:
            assert abs(ratio-mp.mpf("1.06431")) < mp.mpf("5e-6")
        print("D_t <=", cut, "crossing / turn =", mp.nstr(ratio, 16))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    with mp.workdps(60):
        main()
