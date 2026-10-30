# MiNNLO Z reference: NanoGen vs NanoAOD production settings

Question: why does the m > 50 GeV NanoGen sample (`DYJetsTo{MuMu,EE}_H2ErratumFix_PDFExt_2WVars`, UL16
wmLHENanoGENpruned) differ from the NanoAOD samples (`DYJetsToMuMu_H2ErratumFix[_PDFExt]`, UL16/17/18, custom
NanoV9) by 0.1-0.3% in the pre-FSR boson pT shape, with the same central PDF?

## Production settings

Sources: the McM requests (public REST API), the `ParameterSets` tree of the files (all tracked generator
parameters, decoded), and the gridpacks on cvmfs.

| | NanoAOD (6 datasets) | NanoGen (mumu, ee) |
|---|---|---|
| root request (2016 PDFExt) | SMP-RunIISummer20UL16wmLHEGEN-00645, CMSSW_10_6_35 | SMP-RunIISummer20UL16wmLHENanoGENpruned-00029, CMSSW_10_6_32_patch1 |
| gridpack dir | `13TeV/powheg/Vj_MiNNLO/` | `13TeV/powheg/Vj_MiNNLO_Keep_only_QCD_sin_square_thetaw/` |
| gridpack | `...ZJToMuMu-suggested-nnpdf31-ncalls-doublefsr-q139-powheg-MiNNLO31-svn3900-ew-rwl6-j200-st2fix-ana-hoppetweights-ymax20[-pdf3].tgz` | `...ZJTo{MuMu,EE}-suggested-nnpdf31-ncalls-doublefsr-q139-finerGrid_v3-powheg-MiNNLO31-svn3900-ew-rwl6-j200-st2fix-ana-hoppetweights-ymax20-pdf3-adds2wvars.tgz` |
| `pwhg_main` | one build for nominal and PDFExt (md5 83f9b8b9), integration grids identical | different build (md5 e77bf1c8), built from `powhegboxV2_rev3987_date20220622` |
| grid integration per job (200 jobs) | ncall1 = ncall2 = 2e5, itmx1 = itmx2 = 1 | ncall1 = ncall2 = 5e5, itmx1 = itmx2 = 5 |
| upper-bound setup (stage 3) | nubound 2e5, a single job | nubound 1e6, 200 jobs |
| stage-3 counters | 839 upper-bound failures, 388081 NaN exceptions | 51550 upper-bound failures in 8.2e8 vetoed calls, no NaN exception |
| stage-2 cross section | 2001.9 +- 6.4 pb, negative fraction 7.88% | 2012.4 +- 4.9 pb, negative fraction 7.72% |
| event weight w0 | 2374.19 | 2374.66 |
| LHE weights | scale, many PDF sets, mass, width, Q0, largeptscales | scale, 2 PDF members, 11 sin2thetaW, CKM |

Identical in both: all MiNNLO physics inputs (LHA 306000, Q0 1.390985, modlog_p 6, largeptscales 0, doublefsr 1,
bornktmin 0.26, foldings 5/2/2, min_Z_mass 50, withdamp 1, ubexcess_correct 1, sudscalevar, profiledscales), the
Pythia8 tracked settings (CP5, PS weights, pTmaxMatch 1/1, primordialKThard 2.225001, hardKTOnlyLHE, dipoleRecoil 1,
QED shower off for leptons), the PHOTOS fragment settings, and the generator libraries (Pythia 8.240, Photos++ 3.61,
LHAPDF 6.2.3). The keyword set compiled into the two binaries is the same; the NanoAOD build additionally contains
an analysis routine. The only explicit card differences besides the integration statistics are reweighting
bookkeeping (`storeinfo_rwgt`, `rwl_group_events`, `lhapdf6maxsets`) and `withnegweights 1`, which matches the
default (both samples have 7.5-7.7% negative weights).

Workflow: the NanoGen step prunes GenPart (`pruneGenParticlesNano`) and stores full precision
(`setGenFullPrecision`); the custom NanoV9 keeps the pre-FSR (PHOTOS status 746 / hard-process) leptons at full
float precision too. Both store lepton mass 0, so the pre-FSR boson is computed identically.

## Mechanism

POWHEG with `ubexcess_correct 1` gives events where the B-tilde (or remnant) integrand f exceeds the
upper-bounding envelope a weight |w| = r w0 with r = f / f_bound > 1 (`integrator.f`, POWHEG-BOX-V2 r3987). The
coarser integration of the NanoAOD gridpack violates the envelope about five times more often than the NanoGen one,
mostly at low pT. WRemnants uses `copysign(1, genWeight)` in every histmaker and so drops r - 1, which leaves a
gridpack-dependent shape bias in the sign-weighted spectra. Violations of the radiation envelope are only counted
(`gen_radiation.f`), not compensated; the NanoAOD single-job radiation bounds lie below the values of all 200
NanoGen jobs for many flavour channels, so the gridpacks can also differ in ways no weight undoes.

## Diagnostic

`weight_diag.py` fills the LHE-level and pre-FSR (m, |Y|, pT) spectra with sign weights and with true weights
(genWeight / w0; numerically pathological events with |r| > 1000 removed). `plot_weight_diag.py` makes the plots and
`summary.json`. Statistics: full NanoAOD, one NanoGen file in five per flavour.

| sample | events | events above the envelope | weight dropped by sign weights | events with r > 1000 |
|---|---|---|---|---|
| NanoAOD mumu | 9.73e8 | 0.304% | 0.254% | 115 (r up to 3e17) |
| NanoGen mumu (1/5) | 9.92e8 | 0.066% | 0.040% | 559 |
| NanoGen ee (1/5) | 9.49e8 | 0.066% | 0.040% | 544 |

Within NanoAOD, true/sign - 1 of the pre-FSR pT shape (60 < m < 120, |Y| < 2.5) runs from +0.05% at 2-8 GeV to
-0.25% above 40 GeV; within NanoGen from -0.01% to -0.04%.

| NanoGen / NanoAOD, chi2/ndf | sign weights | true weights |
|---|---|---|
| pre-FSR pT | 287/41 | 86/41 |
| LHE pT | 365/41 | 117/41 |
| pre-FSR pT-integrated mass (excluding 40-50 GeV) | 64/25 | 66/25 |
| LHE mass (excluding 40-50 GeV) | 53/25 | 55/25 |
| pre-FSR \|Y\| | 63/16 | 68/16 |

The dropped weights explain the -0.1 to -0.3% high-pT deficit. With true weights a generator-level difference of
about 0.1% remains, visible already at LHE level: LHE pT below 1 GeV (+0.2-0.3%), |Y| above 3 (-0.05 to -0.1%) and
a weaker mass-shape tension. Weights cannot remove it; it is consistent with the uncompensated radiation-envelope
violations. The 40-50 GeV pre-FSR bin holds 4e-6 of the m > 50 mumu events (both productions) and almost none of the
ee events; it is a muon/electron difference, not a production difference.

Conclusion: the reference for the analysis samples is built from the NanoAOD samples, which share the gridpack and
the weight definition with the analysis (`combine.py`, m > 50 group NanoAOD only). New NanoGen events would have to
be generated with the NanoAOD gridpacks to be usable.

## Z -> tautau samples

`DYJetsToTauTau_M-50_AtLeastOneEorMuDecay_H2ErratumFix[_PDF]` (PDF: 2016PostVFP, 2017, 2018; nominal:
2016PostVFP), 1.169e9 events.

- Gridpack `Vj_MiNNLO/...ZJToTauTau-...-ymax20[-pdf3].tgz`: the mumu gridpack with only `vdecaymode 3` changed. The
  binary, integration grids, upper bounds and stage-2 cross section are identical. The Zj code uses massless leptons
  in the matrix element and phase space; the tau mass (`lhfm/taumass`, default 1.777) is set by reshuffling the
  LHE momenta at fixed boson momentum and fixed directions in the boson rest frame.
- Decay filter: `BiasedTauDecayer` (CMSSW_10_6_35) redecays the tau pair, with spin correlations, until one tau
  decays to e or mu. It neither rejects nor reweights events, so the boson kinematics are unaffected.
- Fragment typo: in all four datasets `'TimeShower:QEDshowerByOther = off'` lacks its comma, so Python joins it with
  `'TimeShower:QEDshowerByL = off'` (McM SMP-RunIISummer20UL16wmLHEGEN-00647, and the decoded parameter sets). This
  leaves `QEDshowerByL` at the Pythia default (on). The GenPart record nevertheless shows no tau -> tau gamma shower
  radiation: in events without PHOTOS photons the taus from the Z decay keep their momentum until they decay, and
  the photons attached to taus come from the decays. Any such radiation would act after the pre-FSR copy anyway.
- Weights: w0 = 2374.19, 0.304% of events above the envelope, 0.255% of the weight dropped by sign weights;
  identical to mumu.
- Mass: NanoAOD (and NanoGen) do not store the mass of leptons (`GenPart_mass = 0`, to be taken from the PDG),
  while pt, eta and phi are those of the massive lepton; `define_prefsr_vars` built the pre-FSR boson from
  (pt, eta, phi, GenPart_mass). For taus this biases the boson mass with respect to the generator Z by -117 MeV
  (median; mean -177 MeV, 1% of events below -1.5 GeV) and smears its rapidity (rms 8e-3); for muons the mass is low
  by 0.6 MeV on average, for electrons by 15 eV. `define_prefsr_vars` now uses the PDG masses of all SM leptons
  (`wrem::get_pdgid_mass`, as for the post-FSR leptons; WMass/WRemnants#750), after which the pair reproduces the
  generator boson for every flavour (mean mass difference within 0.05 MeV; the spread comes from the 0.25 GeV
  rounding of the stored boson mass).

tautau / mumu, sign weights. PDG masses: the reference production (`combine.py --withTauTau`,
`plot_tautau_vs_mumu.py`); stored mass and LHE: the weight diagnostic.

| chi2/ndf | pre-FSR, PDG lepton masses | pre-FSR, stored mass (0) | LHE |
|---|---|---|---|
| mass, m > 50, \|Y\| < 2.5 | 29/25 | 1.1e6/25 | 28/25 |
| \|Y\|, 60 < m < 120 | 13/16 | 976/16 | 11/16 |
| pT, 60 < m < 120, \|Y\| < 2.5 | 46/41 | 327/41 | 30/41 |

A0-A7 versus pT (60 < m < 120, |Y| < 2.5): chi2 37, 52, 39, 63, 28, 48, 52, 44 for 41 bins each (sum 364/328).
Inclusive 60 < m < 120: sigma_UL 1927.362 vs 1927.342 pb (+-0.004%), A0 0.12997 vs 0.13008 (+-0.00012),
A4 0.04817 vs 0.04820 (+-0.0001). With the tau mass but the stored muon mass, the mass chi2 was 37/25: the 0.6 MeV of
the muon mass is visible at this statistics. In the mumu reference itself the muon mass changes the mass bins next to
the peak by -0.03% below and +0.03% above it, the pT and |Y| projections by less than 0.004%.

With the PDG masses the tautau samples are statistically equivalent to mumu and are added to the m > 50
reference: `minnlo_dy_helicity_ref_binB_NanoAOD_mumutautau.hdf5` (2.14e9 events at m > 50);
`minnlo_dy_helicity_ref_binB_NanoAOD.hdf5` is mumu only. Both are made with the PDG lepton masses (outputs with the
stored masses in `production/_storedLeptonMass_261030/`). One corrupt file is skipped
(`.../DYJetsToTauTau_..._PDF_.../NanoV9MC2018_TrackFitV722_NanoProdv3/260322_021958/0002/NanoV9MC2018_2560.root`,
basket index beyond the end of the file, 93958 events).

## Official NanoAOD (DAS) samples

Official NanoAOD v9 stores GenPart pt, eta and phi with an 8-bit mantissa (e.g. pt = 3.0, 2.1171875, 6.375), while
the custom NanoAOD on SubMIT (TrackFitV722) keeps the pre-FSR leptons at full precision (22-23 bits). The rounding
smears the pre-FSR boson. In the 10-50 GeV samples, 0.14% of the events of the official NanoAOD (mumu and ee alike)
have a pre-FSR mass below 10 GeV, against 1.4e-6 in the custom NanoAOD, although the LHE masses agree (none below
9.75 GeV). Against the local custom sample, the official mumu sample gives chi2/ndf 66/41 (pT), 81/16 (|Y|) and
42/4 (mass); the official mumu and ee samples agree with each other (37/41, 12/16, 6.6/4). Including the 77.6 M
official mumu events changed the 10-50 GeV part of the reference by 0.01-0.04% (+0.09% in 8-10 GeV).

The DAS samples are therefore not used (`combine.py --withDAS10to50` and `--withEE10to50` add them, for studies
only). The same applies to the mumu 2016 preVFP sample and to the nominal 2017/2018 files missing locally, which
exist only as official NanoAOD.

## Final reference

Inputs are the local custom NanoAOD only, with the PDG lepton masses in the pre-FSR definition:

| file | m > 50 GeV | 10-50 GeV | 2-10 GeV |
|---|---|---|---|
| `minnlo_dy_helicity_ref_binB_NanoAOD.hdf5` | Z -> mumu, 0.97e9 | Z -> mumu (private 2016 postVFP 689 M, 2017 47 M, 2018 9.6 M) | Z -> mumu (Born pT > 10 GeV), 0.11e9 |
| `minnlo_dy_helicity_ref_binB_NanoAOD_mumutautau.hdf5` | Z -> mumu + Z -> tautau, 2.14e9 | same | same |

No electron sample can be used. Above 50 GeV no Z -> ee NanoAOD from the gridpack of the analysis samples exists:
the NanoGen sample is separately integrated, `DYJetsToEE_M-50_massWgtFix` comes from the older
`Vj_NNLOPS/...-svn3756-...` gridpack (the production before the H2 fix), and the mass-binned samples start at
100 GeV and are official NanoAOD. Between 10 and 50 GeV the Z -> ee samples exist only as official NanoAOD.

## 2016 postVFP references (per corrected sample)

A correction made from a reference of exactly the events it is applied to cancels their generator-level statistical
fluctuations (sigma_UL and the A_i) to first order; with a fraction f of the reference made of the corrected events,
a relative variance (1 - f)/N remains. The 2016 postVFP analysis corrects `Zmumu_2016PostVFP` (PDFExt only),
`Zmumu10to50_2016PostVFP`, `Ztautau_2016PostVFP` (PDF) and `Ztautau10to50_2016PostVFP` (private), so there are two
references (`combine.py --set 2016mumu` / `--set 2016tautau`, production `run_2016.sh`):

| file | m > 50 GeV | 10-50 GeV | 2-10 GeV |
|---|---|---|---|
| `minnlo_dy_helicity_ref_binB_2016PostVFP_mumu.hdf5` (`Zmumu_13TeVGen`) | 297.3 M | 688.8 M | 106.4 M |
| `minnlo_dy_helicity_ref_binB_2016PostVFP_tautau.hdf5` (`Ztautau_13TeVGen`) | 148.9 M | 20.0 M (private) | - |

The two agree (2016 tautau / mumu, m > 50: chi2/ndf 29/41 in pT, 12/16 in |Y|, 29/25 in mass, A0-A7 summed 326/328).

`check_reference.py` checks every bin above 10 GeV for sigma_UL > 0 and for a positive denominator of the correction by
helicity, 1 + cos^2 theta + sum A_i P_i, at all angles:

| reference | median stat., 60-120 GeV | ill-defined bins (of 19024) | their cross section | ill-defined in 60<m<120, \|Y\|<2.5, pT<100 |
|---|---|---|---|---|
| Run 2 mumu | 0.67% | 417 | 1e-5 | 0 |
| 2016 mumu | 1.21% | 591 (145 sigma_UL <= 0, 446 bracket <= 0) | 4e-5 | 0 (smallest N_eff 105) |
| 2016 tautau | 1.71% | 968 (192, 776) | 3.4e-4 | 2 (and 10 with N_eff < 100) |

The ill-defined bins sit at |Y| > 3.5 (three quarters of them, at all pT), at pT > 200 GeV, at m > 120 GeV in the first
pT bins, and, for tautau, at 10-50 GeV above 100 GeV in pT, where the private sample has 20 M events. The analysis-
region cases of tautau are in the first pT bin (0-0.5 GeV) at 106-120 GeV. These bins need a fallback when the
correction is built (no correction, or merged bins).

## Bin merging

The private 10-50 GeV tautau sample is dropped (not used in the analysis for now): the 2016 tautau reference covers
m > 50 GeV only.

`merge_bins.py` groups bins where the correction by helicity would be ill-defined, keeping the rectangular grid: the
correction is to be computed on the groups (MiNNLO and SCETlib summed over the same groups) and assigned to every bin
of a group. A group passes if sigma_UL > 0, N_eff >= nmin and the angular bracket stays >= 0.1 at all angles. Bins
are merged only where needed, first along pT, then along mass; |Y| and charge bins are never merged. Results for
m > 50 GeV (16400 bins; no failing group is left in any case):

| reference, nmin | merged bins | at \|Y\| < 2.5 | at \|Y\| 3.5-5 | in 60<m<120, \|Y\|<2.5, pT<100 (8640 bins) |
|---|---|---|---|---|
| 2016 mumu, 100 | 1062 (6.5%) | 2.7%, groups of up to 3 bins | 28%, largest group 134 bins | 0 |
| 2016 tautau, 100 | 1410 (8.6%) | 4.7%, up to 4 bins | 30%, largest 166 bins | 28 |
| 2016 mumu, 1000 | 3402 (20.7%) | 18.4%, up to 9 bins | 40% | 378 |
| 2016 tautau, 1000 | 5308 (32.4%) | 30.8%, up to 12 bins | 49% | 886 |

The group maps for nmin = 100 are in `production/minnlo_dy_helicity_ref_binB_2016PostVFP_{mumu,tautau}_groups.npz`.

## Pre-FSR lepton masses (PR #750)

NanoAOD stores `GenPart_mass = 0` for leptons, but the generator leptons are massive at every stage.

- **LHE:** POWHEG computes the matrix element with massless leptons and writes them massive, keeping the boson
  momentum: `LHEPart_mass` is 1.777 GeV for the taus and 0.1057 GeV for the muons (stored with a 13-bit mantissa).
  In the MiNNLO Zj code (svn r3900, the gridpacks' revision) `finalize_lh` in `Zj/Born.f` declares the Z as the
  resonance whose mass is preserved and calls `lhefinitemasses` (`POWHEG-BOX-V2/reshufflemoms.f`), which gives the
  final-state leptons the masses of `Zj/init_couplings.f`: `lhfm/emass`, `lhfm/mumass`, `lhfm/taumass` with
  defaults 0.000511, 0.1057 and 1.777 GeV. The gridpacks' `powheg.input` sets none of them.
- **MiniAOD** (`miniaod_lepton_mass.py`, 654 tautau and 701 mumu events of the 2016 postVFP samples): the PHOTOS
  pre-FSR copies (status 746), i.e. the pre-FSR leptons of the analysis, have 1.777000 GeV (498 of 498 taus) and
  0.105700 GeV (812 of 812 muons). Pythia keeps the generator's masses (decayed taus: 1308 at 1.777, 7 at 1.77682).
- **Pre-FSR mass against the LHE boson** (`prefsr_mass_vs_lhe.py`, the pre-FSR definition of PR #750, two files per
  sample): Pythia's intrinsic kT and ISR recoil boost the boson. That changes the Collins-Soper angles (A1, A3: the
  pythiakt uncertainty) but not the boson mass, so the pre-FSR dilepton mass has to reproduce the LHE Z mass:

| sample | events | PDG masses - LHE Z mass: median; 1-99% | massless - LHE Z mass: median; 16-84%; mean |
|---|---|---|---|
| Z -> tautau | 201432 | -0.04 MeV; -2.0 to +1.9 MeV | -89 MeV; -194 to -71 MeV; -180 MeV |
| Z -> mumu | 179456 | -0.01 MeV; -1.9 to +1.9 MeV | -0.5 MeV; -1.9 to +0.9 MeV; -0.6 MeV |

The +-2 MeV spread with the PDG masses is the storage precision of the LHE mass. The tau mass used (PDG, 1.77682 GeV)
differs from the generator's 1.777 GeV by 0.18 MeV, which moves the boson mass by about 0.01 MeV.
