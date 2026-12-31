"""Unfiltered pre-FSR Upsilon yields and analytically integrated angular templates."""
import argparse
import json
from pathlib import Path

import h5py
import numpy as np
from build_upsilon_quantiles import BR_MUMU
from make_upsilon_quantile_templates import truth_grid, truth_bin
from make_upsilon_templates import MOMENTS, spin_basis


def angular_integrals(c, phi):
    """Integrate the normalized unpolarized density and its lambda derivatives."""
    dc, dp = np.diff(c), np.diff(phi)
    dc3 = np.diff(c**3)/3
    c_mixed = np.diff(-2/3*np.maximum(0.,1-c*c)**1.5)
    return np.stack([np.outer(dc,dp),np.outer(dc3-dc/3,dp),
                     np.outer(dc-dc3,np.diff(np.sin(2*phi))/2),
                     np.outer(c_mixed,np.diff(np.sin(phi)))],axis=-1)/(4*np.pi)


def build(directory):
    with np.load(directory/"detector_cells.npz") as config:
        grid=truth_grid(config["cells"])
    group={}
    forced_xsec={}
    angular=[]
    uncertainties=[]
    normalization=[]
    edges = (np.array([13.,16.,20.,22.,24.,26.,28.,30.,34.,39.,46.,55.,70.,90.,120.,160.]),
             np.linspace(0.,2.4,13), np.linspace(-1.,1.,17), np.linspace(-np.pi,np.pi,17))
    spectra=[np.zeros((3,len(e)-1)) for e in edges]
    for file in sorted((directory/"gen").glob("gen_*.csv.json")):
        meta=json.loads(file.read_text())
        a=np.genfromtxt(file.with_suffix(""),delimiter=",",names=True)
        if len(a)!=meta["decays"] or meta["accepted"]<1 or meta["sumw"]<=0:
            raise ValueError(f"Generator event count mismatch in {file}")
        s=a["state"].astype(int)
        i=truth_bin(grid,a["pt"],a["y"])
        good=i>=0
        w=a["weight"]*meta["sigma_pb"]/meta["sumw"]*BR_MUMU[s]
        key=(s[good]-1)*len(grid)+i[good]
        sigma=np.bincount(key,weights=w[good],minlength=3*len(grid)).reshape(3,-1)
        group.setdefault(tuple(meta["pthat"]),[]).append(sigma)
        forced_xsec.setdefault(tuple(meta["pthat"]),[]).append(meta["sigma_pb"])
        vals = (a["pt"],np.abs(a["y"]),a["costheta"],a["phi"])
        for j in (1,2,3):
            for k,(v,e) in enumerate(zip(vals,edges)):
                mask=(s==j)&good
                if k==1:
                    mask &= a["pt"]>=20
                # Four independent replicas per stratum for the rate plots.
                # For isotropy, pooling hard-scattering strata improves tail statistics.
                weights=w[mask]/4 if k<2 else None
                spectra[k][j-1]+=np.histogram(v[mask],e,weights=weights)[0]
        basis=spin_basis(a["costheta"][good],a["phi"][good])[:,1:]
        # At fixed pTHat each replica samples an isotropic decay; pool them
        # without cross-section weighting for the angular-generation check.
        angular.append(np.array([basis[s[good]==j].sum(axis=0) for j in (1,2,3)]))
        uncertainties.append(np.array([(basis[s[good]==j]**2).sum(axis=0) for j in (1,2,3)]))
        normalization.append(meta)
    if len(group)!=7 or any(len(rep)!=4 for rep in group.values()):
        raise ValueError("Incomplete unfiltered Pythia reference (7 strata x 4 replicas required)")
    # The official filtered samples use this McM hard-process cross section.
    # Use our independent generator to measure the cell fractions, keeping the
    # numerator and denominator of the detector efficiency on the same scale.
    production_xsec_pb = 658100.
    sampled_xsec_pb = sum(np.mean(x) for x in forced_xsec.values())
    scale = production_xsec_pb / sampled_xsec_pb
    fractions = sum(np.mean(rep, axis=0) for rep in group.values()) / sampled_xsec_pb
    sigma = production_xsec_pb * fractions
    cov = np.zeros((sigma.size, sigma.size))
    for stratum, replicas in group.items():
        # Linear propagation of a ratio. The yield and the total cross
        # section in a stratum come from the same integration replicas.
        residual = np.reshape(replicas, (4,-1)) - np.outer(forced_xsec[stratum], fractions)
        cov += scale**2 * np.cov(residual.T) / len(replicas)
    spectra[0] *= scale
    spectra[1] *= scale
    c=np.linspace(-1,1,13); phi=np.linspace(-np.pi,np.pi,17)
    templates=angular_integrals(c,phi)
    np.testing.assert_allclose(templates.sum(axis=(0,1)),[1,0,0,0],atol=1e-13)
    z=np.sum(angular,axis=0)/np.sqrt(np.sum(uncertainties,axis=0))
    report=dict(unfiltered_events=sum(n['accepted'] for n in normalization),
                pythia_release="CMSSW_10_6_30_patch1 / Pythia 8.240 / CP5",
                sampled_inclusive_xsec_pb=sampled_xsec_pb, production_inclusive_xsec_pb=production_xsec_pb,
                normalization_scale=scale,
                decay_moment_pulls=z.tolist(), grid_sigma_times_BR_pb=sigma.sum(axis=1).tolist(),
                angle_assumption="uniform in cos(theta) and phi at fixed state, pT and Y before PHOTOS")
    path=directory/"generator_templates.hdf5"
    tmp=path.with_suffix(".part.hdf5")
    with h5py.File(tmp,"w") as out:
        out.attrs["description"]="Independent Pythia production prior before PHOTOS, muon filter and ALCARECO"
        out.attrs["moments"]=json.dumps(MOMENTS)
        out.attrs["dimensions"]="state,truth cell,cos(theta),phi,rate or polarization derivative"
        out.attrs["summary"]=json.dumps(report)
        out.attrs["strata"]=json.dumps(normalization)
        out["truth_cells"]=grid
        out["sigma_times_BR_pb"]=sigma
        out["mc_covariance_pb2"]=cov
        out["costheta_edges"]=c
        out["phi_edges"]=phi
        out["unit_angular_integrals"]=templates
        out["unconditional_templates_pb"]=sigma[:,:,None,None,None]*templates[None,None,:,:,:]
    tmp.replace(path)
    (directory/"generator_check.json").write_text(json.dumps(report,indent=2)+"\n")
    plot_reference(directory,edges,spectra,report)
    print(report,flush=True)


def plot_reference(directory, edges, spectra, report):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from plot_upsilon_unfolding import source_diff
    import mplhep as hep
    from wums import plot_tools, output_tools
    hep.style.use(hep.style.ROOT)
    fig,axes=plt.subplots(2,2,figsize=(12,8),layout="constrained")
    labels=(r"$p_{T}^{\Upsilon}$ [GeV]",r"$|Y^{\Upsilon}|$",
            r"$\cos\theta^{*}_{\rm CS}$",r"$\phi^{*}_{\rm CS}$ [rad]")
    for k,(axis,edge,arr,xlabel) in enumerate(zip(axes.flat,edges,spectra,labels)):
        for state,(h,color) in enumerate(zip(arr,("#18719b","#c35a0c","#008365")),1):
            normalized=h/(h.sum() if k>=2 else 1.)/np.diff(edge)
            axis.stairs(normalized,edge,label=rf"$\Upsilon$({state}S)",color=color)
            if k>=2:
                axis.errorbar((edge[1:]+edge[:-1])/2,normalized,
                              np.sqrt(h)/h.sum()/np.diff(edge),fmt="none",ecolor=color,lw=.9)
        axis.set_xlabel(xlabel)
        axis.set_xlim(edge[0],edge[-1])
        if k==0:
            axis.set_yscale("log")
            axis.legend(fontsize=13)
        if k>=2:
            axis.axhline(1/(edge[-1]-edge[0]),color="0.25",ls="--",lw=1)
            axis.set_ylim(bottom=0)
        axis.set_ylabel(("pb / GeV","pb / unit","Decays / unit (normalized)",
                         "Decays / rad (normalized)")[k],fontsize=14)
        axis.set_title((r"$|Y|<2.4$",r"$p_T\geq20$ GeV",
                        "Pooled generator strata","Pooled generator strata")[k],fontsize=13)
    fig.suptitle("Unfiltered pre-FSR Pythia 8.240   ·   CP5   ·   13 TeV",fontsize=18)
    out=directory/"plots"
    out.mkdir(exist_ok=True)
    stem="unconditional_generator"
    plot_tools.save_pdf_and_png(out,stem,fig)
    here=Path(__file__).resolve().parent
    meta={**report,"git_diff":source_diff([here/f for f in (
        "make_upsilon_generator_templates.py","generate_upsilon_prefsr.cc","upsilon_ul16.cmnd",
        "run_upsilon_prefsr.sh","make_upsilon_quantile_templates.py")])}
    output_tools.write_logfile(out,stem,args=argparse.Namespace(directory=str(directory)),
                               wd=str(Path(__file__).resolve().parents[3]),meta_info=meta)
    plt.close(fig)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory",type=Path)
    build(p.parse_args().directory)
