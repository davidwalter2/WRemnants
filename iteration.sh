
fitresult="fitresults_regularize_shapes"
# fitresult="fitresults"

for i in {17..20}
do
    j=$((i + 1))

    # for Z
    python scripts/histmakers/mz_dilepton.py --unfolding --maxFiles '-1' --forceDefaultName -o /scratch/submit/cms/dwalter/histmaker_results/260203_dilepton/ --axes ptll yll --poiAsNoi --unfoldingLevels postfsr --fitresult /scratch/submit/cms/dwalter/rabbit_results/260203_unfolding/w_z/Combination_ZMassDileptonWMass_iteration${i}_forIteration/${fitresult}.hdf5 /scratch/submit/cms/dwalter/rabbit_results/260203_unfolding/w_z/Combination_ZMassDileptonWMass_iteration0_forIteration/fitresults_regularize_shapes.hdf5 --filterProcs Zmumu --postfix iteration${j} -j 300

    # for W
    python scripts/histmakers/mw_with_mu_eta_pt.py -o /scratch/submit/cms/dwalter/histmaker_results/260203_mw/ --unfolding --poiAsNoi --maxFiles '-1' --unfoldingBins 0 16 --pt 32 26 58 --unfoldingInclusive --excludeProcs --unfoldingLevels postfsr --fitresult /scratch/submit/cms/dwalter/rabbit_results/260203_unfolding/w_z/Combination_ZMassDileptonWMass_iteration${i}_forIteration/${fitresult}.hdf5 /scratch/submit/cms/dwalter/rabbit_results/260203_unfolding/w_z/Combination_ZMassDileptonWMass_iteration0_forIteration/fitresults_regularize_shapes.hdf5 --filterProcs Wmunu --noAuxiliaryHistograms --postfix iteration${j} -j 300

    python scripts/rabbit/setupRabbit.py --analysisMode unfolding --unfoldingLevel postfsr --realData -i "/scratch/submit/cms/dwalter/histmaker_results/260203_dilepton/mz_dilepton_iteration0.hdf5,/scratch/submit/cms/dwalter/histmaker_results/260203_dilepton/mz_dilepton_iteration${j}.hdf5" "/scratch/submit/cms/dwalter/histmaker_results/260203_mw/mw_with_mu_eta_pt_scetlib_dyturbo_CT18Z_N3p0LL_N2LO_Corr_maxFiles_m1_iteration0.hdf5,/scratch/submit/cms/dwalter/histmaker_results/260203_mw/mw_with_mu_eta_pt_scetlib_dyturbo_CT18Z_N3p0LL_N2LO_Corr_maxFiles_m1_iteration${j}.hdf5" -o '/scratch/submit/cms/dwalter/rabbit_results/260203_unfolding/w_z/' --fitvar 'ptll-yll' 'eta-pt-charge' --genAxes 'ptVGen-absYVGen' 'absEtaGen-ptGen-qGen' --poiAsNoi --unfoldingScalemap '/scratch/submit/cms/dwalter/rabbit_results/260128_unfolding/z/ZMassDilepton_ptll_yll_initial/fitresults.hdf5' '/scratch/submit/cms/dwalter/rabbit_results/260128_unfolding/w/WMass_eta_pt_charge_initial/fitresults.hdf5' --postfix iteration${j}_forIteration --unfoldingWithFlow --doStatOnlyMasked

    rabbit_fit.py /scratch/submit/cms/dwalter/rabbit_results/260203_unfolding/w_z/Combination_ZMassDileptonWMass_iteration${j}_forIteration/Combination.hdf5 -o /scratch/submit/cms/dwalter/rabbit_results/260203_unfolding/w_z/Combination_ZMassDileptonWMass_iteration${j}_forIteration/ --setConstraintMinimum massShiftW10MeV '-2.6' -t 0 --unblind --binByBinStatMode full --noHessian --saveHists --computeHistErrors -v 4 -m Select 'ch0_masked' -m Select 'ch1_masked' --externalPostfit /scratch/submit/cms/dwalter/rabbit_results/260203_unfolding/w_z/Combination_ZMassDileptonWMass_iteration${i}_forIteration/${fitresult}.hdf5 -r SVD Select 'ch1_masked' 'qGen:1' -r SVD Select 'ch1_masked' 'qGen:0' --postfix 'regularize_shapes' --regularizationStrength 1.85
done