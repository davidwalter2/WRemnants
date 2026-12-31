

ceph=/ceph/submit/data/user/d/david_w/Unfolding
webbase=/home/submit/david_w/public_html/Unfolding/


### z dilepton
project=250711_dilepton
results=$ceph/$project/
histogram_dir=$ceph/results_histmaker/$project


## exact 
# histmaker
python scripts/histmakers/mz_dilepton.py --unfolding --unfoldingLevel postfsr --maxFiles -1 --forceDefaultName -o $histogram_dir --axes ptll yll

histograms=$histogram_dir/mz_dilepton.hdf5
webpage=$webbase/$project/exact/

# setup tensor
python scripts/rabbit/setupRabbit.py --analysisMode unfolding --unfoldingLevel postfsr --realData \
 -i $histograms -o $results --fitvar ptll-yll --genAxes ptVGen-absYVGen --allowNegativeExpectation

# run fit
rabbit_fit.py $results/ZMassDilepton_ptll_yll/ZMassDilepton.hdf5 -o $results/ZMassDilepton_ptll_yll/ -t 0 --unblind --allowNegativePOI \
 --saveHists --computeHistErrors --computeHistCov --computeHistImpacts -m Select ch0_masked -m Project ch0_masked ptVGen -m Project ch0_masked absYVGen -m Project ch0_masked

rabbit_plot_hists.py $results/ZMassDilepton_ptll_yll/fitresults.hdf5 -o $webpage --extraTextLoc '0.05' '0.7' --legCols 1 -m Select --title CMS --subtitle Preliminary --config 'utilities/styles/styles.py' --rrange '0.8' '1.2' --unfoldedXsec --noPrefit --noLowerPanel --ylim 0 21 --titlePos 0

rabbit_plot_hists_uncertainties.py $results/ZMassDilepton_ptll_yll/fitresults.hdf5 -o $webpage --extraTextLoc '0.05' '0.7' --legCols 1 --titlePos 0 --title CMS --subtitle Preliminary --config 'utilities/styles/styles.py' --grouping unfolding --legCols 2 --legPadding 'lower right' --ylim 0 4 -m Select 

# plot xsec
rabbit_plot_hists.py $results/ZMassDilepton_ptll_yll/fitresults.hdf5 \
 -o $webpage --extraTextLoc '0.05' '0.7' --legCols 1 -m Select -m Project ch0_masked ptVGen -m Project ch0_masked absYVGen --yscale '1.2' \
 --title CMS --subtitle Preliminary --config 'utilities/styles/styles.py' --rrange '0.8' '1.2' --unfoldedXsec
# plot xsec uncertainties
rabbit_plot_hists_uncertainties.py $results/ZMassDilepton_ptll_yll/fitresults.hdf5 \
 -o $webpage --extraTextLoc '0.05' '0.7' --legCols 1 -m Select -m Project ch0_masked ptVGen -m Project ch0_masked absYVGen --yscale '1.25' \
 --titlePos 0 --title CMS --subtitle Preliminary --config utilities/styles/styles.py --grouping unfolding --legCols 2 --legPadding 'lower right'
# plot xsec covariance
rabbit_plot_hists_cov.py $results/ZMassDilepton_ptll_yll/fitresults.hdf5 \
 -o $webpage --title CMS --subtitle Preliminary -m Project ch0_masked ptVGen -m Project ch0_masked absYVGen --config utilities/styles/styles.py
# plot xsec corrrelation
rabbit_plot_hists_cov.py $results/ZMassDilepton_ptll_yll/fitresults.hdf5 \
 -o $webpage --title CMS --subtitle Preliminary -m Project ch0_masked ptVGen -m Project ch0_masked absYVGen --config utilities/styles/styles.py --correlation

# setup theory-fit tensor
python scripts/rabbit/setupRabbit.py -i $histograms --fitresult $results/ZMassDilepton_ptll_yll/fitresults.hdf5 --fitAlphaS \
 --fitvar ptVGen-absYVGen -o $results/ZMassDilepton_ptll_yll/ --postfix theoryfit --baseName xnorm --explicitSignalMCstat
# run theory fit
rabbit_fit.py $results/ZMassDilepton_ptll_yll/ZMassDilepton_ptVGen_absYVGen_theoryfit/ZMassDilepton.hdf5 \
 -o $results/ZMassDilepton_ptll_yll/ZMassDilepton_ptVGen_absYVGen_theoryfit/ \
 --doImpacts --globalImpacts --saveHists --computeHistErrors --chisqFit --externalCovariance -t 0 -1 -m Project ch0_masked ptVGen -m Project ch0_masked absYVGen
# plot pulls & impacts
rabbit_plot_pulls_and_impacts.py $results/ZMassDilepton_ptll_yll/ZMassDilepton_ptVGen_absYVGen_theoryfit/fitresults.hdf5 \
 --grouping max --config 'utilities/styles/styles.py' -o $webpage -n 50 --otherExtensions pdf png --showNumbers --oneSidedImpacts -s absimpact --scale 1.5


# setup tensor to be used for iterative unfolding
python scripts/rabbit/setupRabbit.py --analysisMode unfolding --unfoldingLevel postfsr --realData \
 -i $histograms -o $results --fitvar ptll-yll --genAxes ptVGen-absYVGen --allowNegativeExpectation --unfoldingWithFlow

# run fit
rabbit_fit.py $results/ZMassDilepton_ptll_yll/ZMassDilepton.hdf5 -o $results/ZMassDilepton_ptll_yll/ -t -1 --unblind --allowNegativePOI --saveHists -m Select ch0_masked
#  --saveHistsForIteration -m Select ch0_masked


## POI as NOI

# initial histmaker
python scripts/histmakers/mz_dilepton.py --unfolding --maxFiles -1 --forceDefaultName -o $histogram_dir --axes ptll yll --poiAsNoi --postfix poiAsNoi

# plot inputdata
rabbit_plot_inputdata.py $resultdir/ZMassDilepton.hdf5 -o $webpage

# iterative linearized unfolding; histmaker iterations
for i in $(seq 1 9); do
    idx=_$i
    resultdir=$results/ZMassDilepton_ptll_yll_poiAsNoi$idx

    histograms=$histogram_dir/mz_dilepton_poiAsNoi$idx.hdf5
    webpage=$webbase/$project/linearized/iteration$idx

    # setup tensor
    python scripts/rabbit/setupRabbit.py --analysisMode unfolding --unfoldingLevel postfsr --realData -i $histograms -o $results --fitvar ptll-yll --genAxes ptVGen-absYVGen --postfix poiAsNoi$idx --poiAsNoi --scaleNormXsecHistYields '0.1' --unfoldingWithFlow

    # run initial fit
    rabbit_fit.py $resultdir/ZMassDilepton.hdf5 -o $resultdir/ -t 0

    # setup tensor again with fitresult to set proper variation ranges
    python scripts/rabbit/setupRabbit.py --analysisMode unfolding --unfoldingLevel postfsr --realData -i $histograms -o $results --fitvar ptll-yll --genAxes ptVGen-absYVGen --postfix poiAsNoi$idx --poiAsNoi --scaleNormXsecHistYields '0.1' --unfoldingWithFlow --unfoldingScalemap $resultdir/fitresults.hdf5

    # run fit again
    rabbit_fit.py $resultdir/ZMassDilepton.hdf5 -o $resultdir/ -t 0 --saveHists --computeHistErrors --computeHistCov --computeHistImpacts -m Select ch0_masked -m Project ch0_masked ptVGen -m Project ch0_masked absYVGen -m Project ch0_masked

    # plot intermediate result
    rabbit_plot_hists.py $resultdir/fitresults.hdf5 -o $webpage --extraTextLoc '0.05' '0.7' --legCols 1 -m Select --title CMS --subtitle Preliminary --config 'utilities/styles/styles.py' --rrange '0.8' '1.2' --unfoldedXsec --noPrefit --noLowerPanel --ylim 0 21 --titlePos 0

    rabbit_plot_hists_uncertainties.py $resultdir/fitresults.hdf5 -o $webpage --extraTextLoc '0.05' '0.7' --legCols 1 --titlePos 0 --title CMS --subtitle Preliminary --config 'utilities/styles/styles.py' --grouping unfolding --legCols 2 --legPadding 'lower right' --ylim 0 4 -m Select 


    python scripts/histmakers/mz_dilepton.py --unfolding --maxFiles -1 --forceDefaultName -o $histogram_dir --axes ptll yll --poiAsNoi --postfix poiAsNoi${idx} \
    --fitresult $results/ZMassDilepton_ptll_yll_poiAsNoi_rescale/fitresults.hdf5 --unfoldingLevel postfsr

resultdir=$results/ZMassDilepton_ptll_yll_poiAsNoi_$idx
histograms=$histogram_dir/mz_dilepton_poiAsNoi$idx.hdf5
webpage=$webbase/$project/linearized/iteration0_rescale

# setup tensor
python scripts/rabbit/setupRabbit.py --analysisMode unfolding --unfoldingLevel postfsr --realData \
 -i $histograms -o $results --fitvar ptll-yll --genAxes ptVGen-absYVGen \
 --postfix poiAsNoi$idx --poiAsNoi --scaleNormXsecHistYields '0.01'

# run final fit
rabbit_fit.py $resultdir/ZMassDilepton.hdf5 -o $resultdir/ -t 0 --unblind \
 --saveHists --computeHistErrors --computeHistCov --computeHistImpacts -m Select ch0_masked -m Project ch0_masked ptVGen -m Project ch0_masked absYVGen -m Project ch0_masked


# plot xsec
rabbit_plot_hists.py $resultdir/fitresults.hdf5 \
 -o $webpage --extraTextLoc '0.05' '0.7' --legCols 1 -m Select -m Project ch0_masked ptVGen -m Project ch0_masked absYVGen --yscale '1.2' \
 --title CMS --subtitle Preliminary --config 'utilities/styles/styles.py' --rrange '0.8' '1.2' --unfoldedXsec
# plot xsec uncertainties
rabbit_plot_hists_uncertainties.py $resultdir/fitresults.hdf5 \
 -o $webpage --extraTextLoc '0.05' '0.7' --legCols 1 -m Select -m Project ch0_masked ptVGen -m Project ch0_masked absYVGen --yscale '1.25' \
 --titlePos 0 --title CMS --subtitle Preliminary --config utilities/styles/styles.py --grouping unfolding --legCols 2 --legPadding 'lower right'
# plot xsec covariance
rabbit_plot_hists_cov.py $resultdir/fitresults.hdf5 \
 -o $webpage --title CMS --subtitle Preliminary -m Project ch0_masked ptVGen -m Project ch0_masked absYVGen --config utilities/styles/styles.py
# plot xsec corrrelation
rabbit_plot_hists_cov.py $resultdir/fitresults.hdf5 \
 -o $webpage --title CMS --subtitle Preliminary -m Project ch0_masked ptVGen -m Project ch0_masked absYVGen --config utilities/styles/styles.py --correlation




# # setup theory-fit tensor
# python scripts/rabbit/setupRabbit.py -i $histograms --fitresult $results/ZMassDilepton_ptll_yll_poiAsNoi/fitresults.hdf5 --fitAlphaS \
#  --fitvar ptVGen-absYVGen -o $results/ZMassDilepton_ptll_yll_poiAsNoi/ --postfix theoryfit --baseName xnorm --explicitSignalMCstat
# # run theory fit
# rabbit_fit.py $results/ZMassDilepton_ptll_yll_poiAsNoi/ZMassDilepton_ptVGen_absYVGen_theoryfit/ZMassDilepton.hdf5 \
#  -o $results/ZMassDilepton_ptll_yll_poiAsNoi/ZMassDilepton_ptVGen_absYVGen_theoryfit/ \
#  --doImpacts --globalImpacts --saveHists --computeHistErrors --chisqFit --externalCovariance -t - -1 -m Project ch0_masked ptVGen -m Project ch0_masked absYVGen
# # plot pulls & impacts
# rabbit_plot_pulls_and_impacts.py $results/ZMassDilepton_ptll_yll_poiAsNoi/ZMassDilepton_ptVGen_absYVGen_theoryfit/fitresults.hdf5 \
#  --grouping max --config 'utilities/styles/styles.py' -o $webpage -n 50 --otherExtensions pdf png --showNumbers --oneSidedImpacts -s absimpact --scale 1.5






### wlike unfolding exact
project=250317_unfolding_wlike/iteration1
results=$ceph/$project/
histogram_dir=$ceph/results_histmaker/250301_unfolding_wlike

# histmaker
python scripts/histmakers/mz_wlike_with_mu_eta_pt.py --dataPath '/ceph/submit/cms/wmass/NanoAOD/' \
 --unfolding --maxFiles -1 -o $histogram_dir

histograms=$histogram_dir/mz_wlike_with_mu_eta_pt_scetlib_dyturboCorr_maxFiles_m1.hdf5
webpage=$webbase/$project


### wlike unfolding POI as NOI

# histmaker
python scripts/histmakers/mz_wlike_with_mu_eta_pt.py --dataPath '/ceph/submit/cms/wmass/NanoAOD/' \
 --unfolding --maxFiles -1 -o $histogram_dir --poiAsNoi --unfoldingBins 0 18 --pt 36 26 62

histograms=$histogram_dir/mz_wlike_with_mu_eta_pt_scetlib_dyturboCorr_maxFiles_m1.hdf5
webpage=$webbase/$project/

# histmaker second iteration
python scripts/histmakers/mz_wlike_with_mu_eta_pt.py --dataPath '/ceph/submit/cms/wmass/NanoAOD/' \
 --unfolding --maxFiles -1 -o $histogram_dir --poiAsNoi --unfoldingBins 0 18 --pt 36 26 62 \
 --fitresult $results/ZMassWLike_absEtaGen_ptGen_qGen_poiAsNoi/fitresults.hdf5 --postfix iteration1

histograms=$histogram_dir/mz_wlike_with_mu_eta_pt_scetlib_dyturboCorr_maxFiles_m1_iteration1.hdf5
webpage=$webbase/$project

## data, correlate BBB stat

# setup tensor
python scripts/rabbit/setupRabbit.py --analysisMode unfolding --unfoldingLevel postfsr --realData \
 -i $histograms -o $results --fitvar eta-pt-charge --genAxes 'absEtaGen-ptGen-qGen' \
 --postfix poiAsNoi --poiAsNoi --scaleNormXsecHistYields '0.01' --explicitSignalMCstat

# run fit
rabbit_fit.py $results/ZMassWLike_eta_pt_charge_poiAsNoi/ZMassWLike.hdf5 \
 -o $results/ZMassWLike_eta_pt_charge_poiAsNoi/ -t 0 \
 --saveHists --computeHistErrors --computeHistCov --computeHistImpacts -m Project ch0_masked ptGen -m Project ch0_masked absEtaGen -m Project ch0_masked

# # setup gen tensor 
# python scripts/rabbit/setupRabbit.py --analysisMode unfolding --baseName postfsr --unfoldingLevel postfsr \
#  -i $histograms -o $results --genAxes 'absEtaGen-ptGen-qGen' --fitvar 'absEtaGen-ptGen-qGen' --filterProcGroups Zmumu \
#  --postfix poiAsNoi --poiAsNoi --scaleNormXsecHistYields '0.01' --explicitSignalMCstat

# # extract xsec
# rabbit_fit.py $results/ZMassWLike_absEtaGen_ptGen_qGen_poiAsNoi/ZMassWLike.hdf5 \
#  -o $results/ZMassWLike_absEtaGen_ptGen_qGen_poiAsNoi/ --externalPostfit $results/ZMassWLike_eta_pt_charge_poiAsNoi/fitresults.hdf5 \
#  --saveHists --computeHistErrors --computeHistCov --noChi2 -m Project ch0 ptGen -m Project ch0 absEtaGen -t 0

# plot xsec
rabbit_plot_hists.py $results/ZMassWLike_absEtaGen_ptGen_qGen_poiAsNoi/fitresults.hdf5 \
 -o $webpage --extraTextLoc '0.05' '0.7' --legCols 1 -m Project ch0_masked ptGen -m Project ch0_masked absEtaGen --yscale '1.2' \
 --title CMS --subtitle Preliminary --config 'utilities/styles/styles.py' --rrange '0.8' '1.2' --unfoldedXsec --invertAxes

# plot xsec uncertainties
rabbit_plot_hists_uncertainties.py $results/ZMassWLike_absEtaGen_ptGen_qGen_poiAsNoi/fitresults.hdf5 \
 -o $webpage --extraTextLoc '0.05' '0.7' --legCols 1 -m Project ch0_masked ptGen -m Project ch0_masked absEtaGen --yscale '1.2' \
 --title CMS --subtitle Preliminary --config utilities/styles/styles.py --grouping max --legCols 2 --legPadding 'lower right' --invertAxes

# plot xsec covariance
rabbit_plot_hists_cov.py $results/ZMassWLike_absEtaGen_ptGen_qGen_poiAsNoi/fitresults.hdf5 \
 -o $webpage --title CMS --subtitle Preliminary -m Project ch0_masked ptGen -m Project ch0_masked absEtaGen --config utilities/styles/styles.py

# plot xsec corrrelation
rabbit_plot_hists_cov.py $results/ZMassWLike_absEtaGen_ptGen_qGen_poiAsNoi/fitresults.hdf5 \
 -o $webpage --title CMS --subtitle Preliminary -m Project ch0_masked ptGen -m Project ch0_masked absEtaGen --config utilities/styles/styles.py --correlation

# setup theory-fit tensor
python scripts/rabbit/setupRabbit.py -i $histograms --fitresult $results/ZMassWLike_absEtaGen_ptGen_qGen_poiAsNoi/fitresults.hdf5 \
 --fitvar 'absEtaGen-ptGen-qGen' -o $results/ZMassWLike_absEtaGen_ptGen_qGen_poiAsNoi/ --postfix theoryfit --baseName postfsr --explicitSignalMCstat

# run theory fit
rabbit_fit.py $results/ZMassWLike_absEtaGen_ptGen_qGen_poiAsNoi/ZMassWLike_absEtaGen_ptGen_qGen_theoryfit/ZMassWLike.hdf5 \
 -o $results/ZMassWLike_absEtaGen_ptGen_qGen_poiAsNoi/ZMassWLike_absEtaGen_ptGen_qGen_theoryfit/ \
 --doImpacts --globalImpacts --saveHists --computeHistErrors --chisqFit --externalCovariance -t -1 0 -m Project ch0 ptGen -m Project ch0 absEtaGen

# plot pulls & impacts
rabbit_plot_pulls_and_impacts.py $results/ZMassWLike_absEtaGen_ptGen_qGen_poiAsNoi/ZMassWLike_absEtaGen_ptGen_qGen_theoryfit/fitresults.hdf5 \
 --grouping max --config 'utilities/styles/styles.py' -o $webpage -n 50 --otherExtensions pdf png --showNumbers --oneSidedImpacts -s absimpact --scale 100



### wlike unfolding POI as NOI
project=250301_unfolding_wlike/flipEventNumberSplitting/iteration1
results=$ceph/$project/
histogram_dir=$ceph/results_histmaker/250301_unfolding_wlike

# histmaker
python scripts/histmakers/mz_wlike_with_mu_eta_pt.py --dataPath '/ceph/submit/cms/wmass/NanoAOD/' \
 --unfolding --maxFiles -1 -o $histogram_dir --poiAsNoi --unfoldingBins 0 18 --pt 36 26 62 --flipEventNumberSplitting --postfix flipEventNumberSplitting 

histograms=$histogram_dir/mz_wlike_with_mu_eta_pt_scetlib_dyturboCorr_maxFiles_m1_flipEventNumberSplitting.hdf5
webpage=$webbase/$project/

# histmaker second iteration
python scripts/histmakers/mz_wlike_with_mu_eta_pt.py --dataPath '/ceph/submit/cms/wmass/NanoAOD/' \
 --unfolding --maxFiles -1 -o $histogram_dir --poiAsNoi --unfoldingBins 0 18 --pt 36 26 62 \
 --fitresult $results/ZMassWLike_absEtaGen_ptGen_qGen_poiAsNoi/fitresults.hdf5 --flipEventNumberSplitting --postfix flipEventNumberSplitting_iteration1

histograms=$histogram_dir/mz_wlike_with_mu_eta_pt_scetlib_dyturboCorr_maxFiles_m1_flipEventNumberSplitting_iteration1.hdf5
webpage=$webbase/$project

# ...

### WMass unfolding POI as NOI
project=250301_mw_unfolding/iteration1
results=$ceph/$project/
histogram_dir=$ceph/results_histmaker/250228_mw_unfolding

# histmaker
python scripts/histmakers/mw_with_mu_eta_pt.py --dataPath '/ceph/submit/cms/wmass/NanoAOD/' \
 --unfolding --maxFiles -1  --unfoldingBins 0 16 --pt 32 26 58 -o $histogram_dir --poiAsNoi

histograms=$histogram_dir/mw_with_mu_eta_pt_scetlib_dyturboCorr_maxFiles_m1.hdf5
webpage=$webbase/$project/

# histmaker second iteration
python scripts/histmakers/mw_with_mu_eta_pt.py --dataPath '/ceph/submit/cms/wmass/NanoAOD/' \
 --unfolding --maxFiles -1 --unfoldingBins 0 16 --pt 32 26 58 -o $histogram_dir --poiAsNoi \
 --fitresult $results/WMass_absEtaGen_ptGen_qGen_poiAsNoi/fitresults_data.hdf5 --postfix iteration1

histograms=$histogram_dir/mw_with_mu_eta_pt_scetlib_dyturboCorr_maxFiles_m1_iteration1.hdf5
webpage=$webbase/$project/

# setup tensor
python scripts/rabbit/setupRabbit.py --analysisMode unfolding --unfoldingLevel postfsr --realData \
 -i $histograms -o $results --genAxes 'absEtaGen-ptGen-qGen' \
 --postfix poiAsNoi --poiAsNoi --scaleNormXsecHistYields '0.01' --explicitSignalMCstat

# run fit
rabbit_fit.py $results/WMass_eta_pt_charge_poiAsNoi/WMass.hdf5 \
 -o $results/WMass_eta_pt_charge_poiAsNoi/ -t -1 0

# setup gen tensor 
python scripts/rabbit/setupRabbit.py --analysisMode unfolding --baseName postfsr  --unfoldingLevel postfsr \
 -i $histograms -o $results --genAxes 'absEtaGen-ptGen-qGen' --fitvar 'absEtaGen-ptGen-qGen' --filterProcGroups Wmunu \
 --postfix poiAsNoi --poiAsNoi --scaleNormXsecHistYields '0.01' --explicitSignalMCstat

# extract xsec
rabbit_fit.py $results/WMass_absEtaGen_ptGen_qGen_poiAsNoi/WMass.hdf5 \
 -o $results/WMass_absEtaGen_ptGen_qGen_poiAsNoi/ --externalPostfit  $results/WMass_eta_pt_charge_poiAsNoi/fitresults.hdf5 \
 --saveHists --computeHistErrors --computeHistCov --noChi2 -m Project ch0 ptGen -m Project ch0 absEtaGen -t 0 --postfix data

# plot xsec
rabbit_plot_hists.py $results/WMass_absEtaGen_ptGen_qGen_poiAsNoi/fitresults_data.hdf5 \
 -o $webpage/ --extraTextLoc '0.05' '0.7' --legCols 1 -m Project ch0 ptGen -m Project ch0 absEtaGen --yscale '1.2' \
 --title CMS --subtitle Preliminary --config 'utilities/styles/styles.py' --rrange '0.8' '1.2' --unfoldedXsec --invertAxes

# plot xsec uncertainties
rabbit_plot_hists_uncertainties.py $results/WMass_absEtaGen_ptGen_qGen_poiAsNoi/fitresults_data.hdf5 \
 -o $webpage/ --extraTextLoc '0.05' '0.7' --legCols 1 -m Project ch0 ptGen -m Project ch0 absEtaGen --yscale '1.2' \
 --title CMS --subtitle Preliminary --config utilities/styles/styles.py --grouping max --legCols 2 --legPadding 'lower right' --invertAxes

# plot xsec covariance
rabbit_plot_hists_cov.py $results/WMass_absEtaGen_ptGen_qGen_poiAsNoi/fitresults_data.hdf5 \
 -o $webpage/ --title CMS --subtitle Preliminary -m Project ch0 ptGen -m Project ch0 absEtaGen --config utilities/styles/styles.py

# plot xsec corrrelation
rabbit_plot_hists_cov.py $results/WMass_absEtaGen_ptGen_qGen_poiAsNoi/fitresults_data.hdf5 \
 -o $webpage/ --title CMS --subtitle Preliminary -m Project ch0 ptGen -m Project ch0 absEtaGen --config utilities/styles/styles.py --correlation



# histmaker on independent gen events
python scripts/histmakers/mw_with_mu_eta_pt.py --dataPath '/ceph/submit/cms/wmass/NanoAOD/' \
 --unfolding --maxFiles -1  --unfoldingBins 0 16 --pt 32 26 58 -o $histogram_dir --poiAsNoi --xnormOnly --postfix theoryfit

histograms=$histogram_dir/mw_with_mu_eta_pt_scetlib_dyturboCorr_maxFiles_m1_theoryfit.hdf5
webpage=$webbase/$project/

# setup theory-fit tensor
python scripts/rabbit/setupRabbit.py -i $histograms --fitresult $results/WMass_absEtaGen_ptGen_qGen_poiAsNoi/fitresults_data.hdf5 \
 --fitvar 'absEtaGen-ptGen-qGen' -o $results/WMass_absEtaGen_ptGen_qGen_poiAsNoi/ --postfix theoryfit_data --baseName postfsr --explicitSignalMCstat

# run theory fit
rabbit_fit.py $results/WMass_absEtaGen_ptGen_qGen_poiAsNoi/WMass_absEtaGen_ptGen_qGen_theoryfit_data/WMass.hdf5 \
 -o $results/WMass_absEtaGen_ptGen_qGen_poiAsNoi/WMass_absEtaGen_ptGen_qGen_theoryfit_data/ \
 --doImpacts --globalImpacts --saveHists --computeHistErrors --chisqFit --externalCovariance -t 0 -m Project ch0 ptGen -m Project ch0 absEtaGen

# plot pulls & impacts
rabbit_plot_pulls_and_impacts.py $results/WMass_absEtaGen_ptGen_qGen_poiAsNoi/WMass_absEtaGen_ptGen_qGen_theoryfit_data/fitresults.hdf5 \
 --grouping max --config 'utilities/styles/styles.py' -o $webpage/ -n 50 --otherExtensions pdf png --showNumbers --oneSidedImpacts -s absimpact --scale 100



 python /work/submit/david_w/WRemnants/rabbit/bin/rabbit_fit.py 
 /home/submit/david_w/ceph/250417_mz_unfolding_full/ZMassDilepton_ptll_yll_cosThetaStarll_phiStarll_linearized/ZMassDilepton.hdf5 
 -o /home/submit/david_w/ceph/250417_mz_unfolding_full/ZMassDilepton_ptll_yll_cosThetaStarll_phiStarll_linearized/ 
 --chisqFit --binByBinStatType normal -t 0
 --doImpacts --globalImpacts --saveHists --computeHistErrors --computeHistImpacts --computeHistCov 
 -m Ratio 'ch0_masked' 'ch0_masked' 'helicitySig:1' 'helicitySig:0' 
 -m Ratio 'ch0_masked' 'ch0_masked' 'helicitySig:2' 'helicitySig:0' 
 -m Ratio 'ch0_masked' 'ch0_masked' 'helicitySig:3' 'helicitySig:0' 
 -m Ratio 'ch0_masked' 'ch0_masked' 'helicitySig:4' 'helicitySig:0' 
 -m Ratio 'ch0_masked' 'ch0_masked' 'helicitySig:5' 'helicitySig:0' 
 -m Ratio 'ch0_masked' 'ch0_masked' 'helicitySig:6' 'helicitySig:0' 
 -m Ratio 'ch0_masked' 'ch0_masked' 'helicitySig:7' 'helicitySig:0' 
 -m Ratio 'ch0_masked' 'ch0_masked' 'helicitySig:8' 'helicitySig:0' 
 -m Ratio 'ch0_masked' 'ch0_masked' 'helicitySig:1,absYVGen:slice(None)' 'helicitySig:0,absYVGen:slice(None)' 
 -m Ratio 'ch0_masked' 'ch0_masked' 'helicitySig:2,absYVGen:slice(None)' 'helicitySig:0,absYVGen:slice(None)' 
 -m Ratio 'ch0_masked' 'ch0_masked' 'helicitySig:3,absYVGen:slice(None)' 'helicitySig:0,absYVGen:slice(None)' 
 -m Ratio 'ch0_masked' 'ch0_masked' 'helicitySig:4,absYVGen:slice(None)' 'helicitySig:0,absYVGen:slice(None)' 
 -m Ratio 'ch0_masked' 'ch0_masked' 'helicitySig:5,absYVGen:slice(None)' 'helicitySig:0,absYVGen:slice(None)' 
 -m Ratio 'ch0_masked' 'ch0_masked' 'helicitySig:6,absYVGen:slice(None)' 'helicitySig:0,absYVGen:slice(None)' 
 -m Ratio 'ch0_masked' 'ch0_masked' 'helicitySig:7,absYVGen:slice(None)' 'helicitySig:0,absYVGen:slice(None)' 
 -m Ratio 'ch0_masked' 'ch0_masked' 'helicitySig:8,absYVGen:slice(None)' 'helicitySig:0,absYVGen:slice(None)'
