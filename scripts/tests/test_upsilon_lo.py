"""Pointwise tests for the MuOnia tree-level NRQCD benchmarks."""
import numpy as np

from scripts.studies.quarkonia.predict_upsilon_lo import M, M2, hard, chi_singlet


def test_frame_and_spin():
    # Construct physical momenta and boost to the rest frame independently
    # of the invariant formulas. Mirror both lab rapidities to check folding.
    for p, y, jet in [(20., .32, -.91), (33., 1.01, 2.), (105., 2.1, .24)]:
        s, h = hard(p, jet-y, 1., 0., 0., 0.)
        for sign in [1, -1]:
            mt = np.hypot(M, p)
            lab = np.array([mt*np.cosh(y), p, 0., sign*mt*np.sinh(y)])
            recoil = np.array([p*np.cosh(jet), -p, 0., sign*p*np.sinh(jet)])
            b = lab[1:]/lab[0]
            gamma = lab[0]/M
            def boost(k):
                return k[1:] + ((gamma-1)*np.dot(b,k[1:])/np.dot(b,b) - gamma*k[0])*b
            def unit(v):
                return v/np.linalg.norm(v)
            beams = [np.array([1., 0., 0., d])*(lab[0]+recoil[0]+d*(lab[3]+recoil[3]))/2
                     for d in [sign,-sign]]
            k1, k2 = map(boost, beams)
            z = unit(unit(k1)-unit(k2))
            x = np.cross(unit(np.cross(k1, -k2)), z)
            t, u = [M2-2*M*np.linalg.norm(k) for k in [k1,k2]]
            np.testing.assert_allclose(s+t+u, M2, atol=1e-8)
            # Leibovich, hep-ph/9610381, A3a contracted with real linear
            # polarizations, then normalized to the Cartesian spin density.
            a = s*s*(s-M2)**2 + t*u*(s*t+t*u+u*s-s*s)
            rho = a*np.eye(3) - 2*M2*(
                t*t*np.outer(k1,k1) + u*u*np.outer(k2,k2) +
                s*s*np.outer(k1+k2,k1+k2))
            rho /= np.trace(rho)
            ai = [2*z@rho@z, -2*x@rho@z, 2*(1-z@rho@z-2*x@rho@x)]
            np.testing.assert_allclose(h[1:4]/h[0], ai, atol=1e-10)


def test_crossing():
    # At fixed positive parent rapidity swapping the two partons and
    # reversing the relative jet rapidity must reverse only H1.
    _, a = hard(24., 1.5, .2, .3, .4, .5)
    _, b = hard(24., -1.5, .2, .4, .3, .5)
    b[[2,6]] *= -1
    np.testing.assert_allclose(a, b)


def test_chi_normalization():
    # Kniehl & Lee hep-ph/0007292 A.2 and A.4 contracted with the spin sum.
    # Check the reduced J=1 rate after removing pi^2 alpha_s^3 / s^2.
    s,t,u = 5*M2, -2*M2, -2*M2
    ldme = .1*(M/2)**2
    for gq,qq,expected in [(0.,1.,56/81), (1.,0.,3136/2187)]:
        got = chi_singlet(s,t,u,0.,gq,0.,qq)[1]
        np.testing.assert_allclose(got*M**5/ldme, expected)
