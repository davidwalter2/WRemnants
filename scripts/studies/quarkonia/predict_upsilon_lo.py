"""LO NRQCD benchmarks for the 13 TeV MuOnia unfolded spectra.

Tree-level collinear 2->2 kernels only. All states use M=2mb. Use the S-wave
endpoint of the CO degeneracy in arXiv:2106.00940 (Tables 1-5). No independent
3PJ octet. No decay recoil. P-wave singlet feed-down is spin averaged.
Values are hypotheses, not a reproduction of a published inclusive calculation.
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss

PT = [0, 20, 22, 24, 26, 28, 32, 38, 48, None]
Y = [0, .55, 1.25, 2.4]
BR = [.0248, .0193, .0218]
ECM = 13000.
M = 2 * 4.88
M2 = M**2
PDF = "CT14lo"
LABELS = ("LO + approx. feed-down", "LO direct")
# ordered as 3S1[1], 3S1[8], 1S0[8], in GeV^3
LDME = np.array([[10.9, .0556, 5*.0735], [4.5, .0400, 5*.0405], [4.3, .0547, 5*.0054]])
CHI8 = [.0094, .0109, .0069]
# chi[nP, J, daughter nS] radiative branching fractions
CHI_BR = np.array([[[.019,0,0],[.352,0,0],[.180,0,0]],
                   [[.004,.014,0],[.092,.199,0],[.070,.106,0]],
                   [[.002,.002,.005],[.038,.037,.104],[.019,.019,.061]]])


def transverse(nx, nz):
    """(UL, H0, H1, H2) from rho=(I-nn^T)/2, x in the boson pT direction."""
    return np.array([np.ones_like(nx), nx**2, nx*nz, nx**2])


ISO = np.array([1., 2/3, 0., 0.])


def chi_singlet(s, t, u, gg, gq, qg, qq):
    """Spin sums for 3PJ[1], J=0,1,2, with common pi^2 alpha_s^3/s^2 removed.

    Invariant form as in SigmaOnia.cc (Sigma2*3PJ1*), with O_1(3P0)/M^2
    factored out. The singlet kernels already sum over all 2J+1 polarizations.
    The normalization uses the spin sums in Kniehl & Lee hep-ph/0007292
    (A.2 and A.4), see scripts/tests/test_upsilon_lo.py.
    """
    def crossed(a, b, c):
        v = b+c
        return np.array([(a-3*M2)**2*(b*b+c*c),
                         6*a*(4*M2*b*c+a*(b*b+c*c)),
                         2*((6*M2**2+a*a)*v*v-2*b*c*(a*a+6*M2*v))]) / (a*v**4)
    quark = (8/3*qq*crossed(s,t,u) - gq*crossed(t,s,u) - qg*crossed(u,s,t))*16/81
    p, q, r = (s*u+u*t+t*s)/s**2, t*u/s**2, M2/s
    a = r**2*p**4*(r**2-p)**2
    b = r*p**3*q
    c = p**2*q**2
    d = r*p*q**3
    e = r**2*q**4
    z0 = (9*a - 6*b*(2*r**4-5*r*r*p+p*p) - c*(r**4+2*r*r*p-p*p)
          + 2*d*(r*r-p) + 6*e)
    z1 = 3*p*p*q*(r*p*p*(r*r-4*p)+2*q*(-r**4+5*r*r*p+p*p)-15*r*q*q)
    z2 = (12*a - 3*b*(8*r**4-r*r*p+4*p*p) + 2*c*(-7*r**4+43*r*r*p+p*p)
          + d*(16*r*r-61*p) + 12*e)
    gluon = gg * (8/9)*np.array([z0,z1,z2])/(s*q*(q-r*p)**4)
    return (gluon + quark) * (.100*(M/2)**2/M2) / M


def hard(pt, dy, gg, gq, qg, qq):
    """Leibovich hep-ph/9610381 App. A and Cho & Leibovich hep-ph/9511315.

    dy = recoil rapidity minus positive parent rapidity. The negative hemisphere
    gives an equal contribution after swapping beams, including for H1.
    """
    mt = np.hypot(M, pt)
    t = -pt*(pt+mt*np.exp(dy))
    u = -pt*(pt+mt*np.exp(-dy))
    s = M2-t-u
    # Rest-frame directions of incoming 1,2 and outgoing recoil gluon.
    x, z = -pt/mt, M/mt
    n1, n2 = transverse(x,z), transverse(x,-z)
    xr, zr = x*(s+M2)/(s-M2), z*(u-t)/(s-M2)
    nr = transverse(xr,zr)
    np.testing.assert_allclose(xr*xr+zr*zr, 1., atol=1e-12)
    # The tensor for each 3S1 term is a sum of transverse projectors.
    a, b, c = (s-M2)**2, (t-M2)**2, (u-M2)**2
    w = s*s*a + t*t*b + u*u*c
    gluon = gg*(s*s*a*nr + t*t*b*n1 + u*u*c*n2)/(a*b*c)
    cs = (10/81)*M*gluon
    co = (27*(s*s-t*u-M2*s)+19*M2**2)/(36*M**3)*gluon
    co += 8/81*qq*(4*(t*t+u*u)-t*u)*(b*n1+c*n2)/(M**3*t*u*a)
    co -= gq*(4*(s*s+u*u)-s*u)*(c*n2+a*nr)/(27*M**3*s*u*b)
    co -= qg*(4*(s*s+t*t)-s*t)*(b*n1+a*nr)/(27*M**3*s*t*c)
    # Spin-zero octet. The gg expression uses Eq. A.5a with W/2 for its first bracket.
    oct0 = (5/4*gg*(w/2)*((s*s-M2*s+M2**2)**2-t*u*(2*t*t+3*t*u+2*u*u))
            / (s*t*u*a*b*c) + 20/27*qq*(t*t+u*u)/(s*a)
            - 5/18*(gq*(s*s+u*u)/(t*b)+qg*(s*s+t*t)/(u*c)))/M
    chi = chi_singlet(s,t,u,gg,gq,qg,qq)
    return s, np.concatenate([cs,co,oct0[None],chi])


def combine(integrals):
    """Combine spin moments first. Approximate S-to-S transitions with
    Gong et al. arXiv:1305.0748 Table I. No separate S->chi->S terms.
    """
    cs, co, singlet, chi = integrals[:4], integrals[4:8], integrals[8], integrals[9:]
    direct = LDME @ np.array([cs, co, singlet*ISO])
    incl = direct.copy()
    for j, k in enumerate([0., 1/4, 7/20]):
        # Two E1 projections 1 x 1 -> J -> 1 x 1. After tracing over photons
        # the traceless alignment is attenuated by k, the trace is unchanged.
        transfer = k*co + (1-k)*co[0]*ISO
        for n, ldme in enumerate(CHI8):
            feed = chi[j]*ISO + (2*j+1)*ldme*transfer
            incl += CHI_BR[n,j,:,None]*feed
    incl[1] += .106*incl[2]
    incl[0] += .066*incl[2] + .265*incl[1]
    models = np.array([incl, direct])
    models[:,:,1:] /= models[:,:,:1]
    models[:,:,0] *= BR
    return models


def nodes(low, high, n):
    x,w = leggauss(n)
    return low + (x+1)*(high-low)/2, w*(high-low)/2


def integrate(pdf, lo, hi, ymin, ymax, n):
    # Integrate in log pT, |y| and recoil rapidity. The open bin extends
    # to the kinematic endpoint. x1,x2<1 set the recoil integration limits.
    p, wp = nodes(np.log(lo), np.log(hi or ECM/2), n if hi else 4*n)
    y, wy = nodes(ymin, ymax, n)
    r, wr = nodes(-1.,1.,6*n)
    pt, y, r = np.meshgrid(np.exp(p), y, r, indexing="ij")
    mt = np.hypot(M,pt)
    plus, minus = ECM-mt*np.exp(y), ECM-mt*np.exp(-y)
    ok = plus*minus > pt*pt
    low = np.log(pt[ok]/minus[ok])
    half = (np.log(plus[ok]/pt[ok])-low)/2
    jet = low+(r[ok]+1)*half
    weights = (wp[:,None,None]*wy[None,:,None]*wr)[ok]*half
    pt, mt, y = pt[ok], mt[ok], y[ok]
    x1 = (mt*np.exp(y)+pt*np.exp(jet))/ECM
    x2 = (mt*np.exp(-y)+pt*np.exp(-jet))/ECM

    def densities(xs):
        # Light partons u,d,s,c and antiparticles, gluon. LHAPDF returns xf.
        rows = (pdf.xfxQ(float(x),float(m)) for x,m in zip(xs,mt))
        return np.array([[d[i] for i in (21,1,2,3,4,-1,-2,-3,-4)] for d in rows]).T
    f, g = densities(x1), densities(x2)
    qq = (f[1:5]*g[5:]+f[5:]*g[1:5]).sum(axis=0)
    s, terms = hard(pt, jet-y, f[0]*g[0], f[0]*g[1:].sum(axis=0), g[0]*f[1:].sum(axis=0), qq)
    alpha = np.array([pdf.alphasQ(float(m)) for m in mt])
    factor = weights*4*pt**2*np.pi**2*alpha**3/s**2*3.89379372e8
    return combine(terms @ factor)


def main():
    import lhapdf
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    pdf = lhapdf.mkPDF(PDF,0)
    def evaluate(n):
        return np.array([[integrate(pdf,lo,hi,a,b,n) for lo,hi in zip(PT[1:],PT[2:])]
                         for a,b in zip(Y,Y[1:])])
    coarse, fine = evaluate(5), evaluate(9)
    delta = abs(coarse - fine)
    dr = np.max(delta[...,0]/fine[...,0])
    da = np.max(delta[...,1:])
    print("max relative rate and absolute Ai quadrature changes",dr,da)
    assert dr < .002 and da < .001
    assert np.isfinite(fine).all() and (fine[...,0]>0).all()
    assert (fine[:,:,0,:,0] > fine[:,:,1,:,0]).all()
    a0,a1,a2 = np.moveaxis(fine[...,1:],-1,0)
    assert (a0 >= 0).all() and (2-a0 >= abs(a2)).all()
    assert (a0*(2-a0-a2) >= 2*a1**2 - 1e-12).all()
    with (args.out/"predictions.csv").open("w") as f:
        out = csv.writer(f)
        out.writerow(["state","absY_low","absY_high","pt_low_GeV","pt_high_GeV","model",
                      "B_mumu_sigma_bin_pb","A0","A1","A2"])
        for iy,ip,im,j in np.ndindex(fine.shape[:-1]):
            out.writerow([f"Y{j+1}S",*Y[iy:iy+2],PT[ip+1],PT[ip+2] or "inf",LABELS[im],*fine[iy,ip,im,j]])
    for j in range(3):
        for kind, indices in (("rates",[0]),("angular",[1,2,3])):
            payload = dict(edges=PT, absY=Y, state=f"Y{j+1}S", series=[],
                           prefitLabel="Pythia 8",
                           source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
            for im,label in enumerate(LABELS):
                values = {}
                for iy in range(3):
                    for i in indices:
                        key = f"absYVGen_{iy}" + (f"_ai_{i-1}" if i else "")
                        values[key] = [None,*fine[iy,:,im,j,i]]
                payload["series"].append(dict(label=label,values=values))
            (args.out/f"Y{j+1}S_{kind}.json").write_text(json.dumps(payload,indent=2,allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
