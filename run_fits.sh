
# todo: 
# run histmakers
# remove --noTheoryCorrsViaHelicities

### for different PDFs
# setup rabbit
python scripts/rabbit/setupRabbit.py -i '/ceph/submit/data/user/d/david_w/Unfolding/results_histmaker/251009_dilepton/mz_dilepton_poiAsNoi.hdf5' '/ceph/submit/data/user/d/david_w/Unfolding/results_histmaker/251009_mw_unfolding/mw_with_mu_eta_pt_scetlib_dyturboCorr_maxFiles_m1.hdf5' -o '/ceph/submit/data/user/d/david_w/Unfolding/rabbit_results/251010_w_z_combined' -n postfsr --fitvar 'ptVGen-absYVGen' 'absEtaGen-ptGen-qGen' --filterProcGroups Wmunu Zmumu --noTheoryCorrsViaHelicities --postfix CT18Z

for x in CT18 MSHT20 MSHT20aN3LO NNPDF31 NNPDF40 PDF4LHC21; do
	xl=${x,,}

	python scripts/rabbit/setupRabbit.py -i /ceph/submit/data/user/d/david_w/Unfolding/results_histmaker/251009_dilepton/mz_dilepton_xnormOnly_${xl}.hdf5 /ceph/submit/data/user/d/david_w/Unfolding/results_histmaker/251009_mw_unfolding/mw_with_mu_eta_pt_scetlib_dyturboCorr_maxFiles_m1_${xl}_xnormOnly_${xl}.hdf5 -o '/ceph/submit/data/user/d/david_w/Unfolding/rabbit_results/251010_w_z_combined' -n postfsr --fitvar 'ptVGen-absYVGen' 'absEtaGen-ptGen-qGen' --filterProcGroups Wmunu Zmumu --scalePdf '1.0' --noTheoryCorrsViaHelicities --postfix noInflation_${x}
done

for x in CT18 CT18Z MSHT20 MSHT20aN3LO NNPDF31 NNPDF40 PDF4LHC21; do
	# inclusive cross sections with their correlations
	rabbit_fit.py /ceph/submit/data/user/d/david_w/Unfolding/rabbit_results/251010_w_z_combined/Combination_ZMassDileptonWMass_noInflation_${x}/Combination.hdf5 -o /ceph/submit/data/user/d/david_w/Unfolding/rabbit_results/251010_w_z_combined/Combination_ZMassDileptonWMass_noInflation_${x}/ --prefitOnly --saveHists --computeHistErrors --computeHistImpacts --computeHistCov -m Project ch0 -m Project ch1 qGen -m Project ch1 -m Ratio ch1 ch1 'qGen:1,ptGen:sum,absEtaGen:sum' 'qGen:0,ptGen:sum,absEtaGen:sum' -m Ratio ch1 ch0 'qGen:sum,ptGen:sum,absEtaGen:sum' 'ptVGen:sum,absYVGen:sum' --binByBinStatMode full --compositeModel --postfix compositeModel	
	
	# distributions only
	rabbit_fit.py /ceph/submit/data/user/d/david_w/Unfolding/rabbit_results/251010_w_z_combined/Combination_ZMassDileptonWMass_noInflation_${x}/Combination.hdf5 -o /ceph/submit/data/user/d/david_w/Unfolding/rabbit_results/251010_w_z_combined/Combination_ZMassDileptonWMass_noInflation_${x}/ --prefitOnly --saveHists --computeHistErrors --computeHistImpacts -m Select ch1 -m Select ch0 -m Project ch0 ptVGen -m Project ch0 -m Project ch0 absYVGen -m Project ch1 ptGen -m Project ch1 absEtaGen -m Project ch1 qGen -m Project ch1 -m Asymmetry ch1 ch1 'qGen:1' 'qGen:0' -m Ratio ch1 ch1 'qGen:1,ptGen:sum,absEtaGen:sum' 'qGen:0,ptGen:sum,absEtaGen:sum' -m Asymmetry ch1 ch1 'qGen:1,ptGen:sum' 'qGen:0,ptGen:sum' -m Asymmetry ch1 ch1 'qGen:1,absEtaGen:sum' 'qGen:0,absEtaGen:sum' -m Ratio ch1 ch0 'qGen:sum,ptGen:sum,absEtaGen:sum' 'ptVGen:sum,absYVGen:sum' --binByBinStatMode full
done

### for different theory predictions

# setup rabbit
# uncorr
python scripts/rabbit/setupRabbit.py -i /ceph/submit/data/user/d/david_w/Unfolding/results_histmaker/251122_dilepton/mz_dilepton_xnormOnly_MiNNLO.hdf5 /ceph/submit/data/user/d/david_w/Unfolding/results_histmaker/251122_mw_unfolding/mw_with_mu_eta_pt_maxFiles_m1_xnormOnly_MiNNLO.hdf5 -o '/ceph/submit/data/user/d/david_w/Unfolding/rabbit_results/251122_w_z_combined' -n postfsr --fitvar 'ptVGen-absYVGen' 'absEtaGen-ptGen-qGen' --filterProcGroups Wmunu Zmumu --postfix MiNNLO  --noTheoryUnc

# nominal corr
for x in scetlib_dyturbo scetlib_nnlojetN4p0LLN3LO; do
	python scripts/rabbit/setupRabbit.py -i /ceph/submit/data/user/d/david_w/Unfolding/results_histmaker/251122_dilepton/mz_dilepton_xnormOnly_${x}.hdf5 /ceph/submit/data/user/d/david_w/Unfolding/results_histmaker/251122_mw_unfolding/mw_with_mu_eta_pt_${x}Corr_maxFiles_m1_xnormOnly_${x}.hdf5 -o '/ceph/submit/data/user/d/david_w/Unfolding/rabbit_results/251122_w_z_combined' -n postfsr --fitvar 'ptVGen-absYVGen' 'absEtaGen-ptGen-qGen' --filterProcGroups Wmunu Zmumu --postfix ${x}
done

for x in scetlib_dyturboN3p0LL_LatticeNP; do
	python scripts/rabbit/setupRabbit.py -i /ceph/submit/data/user/d/david_w/Unfolding/results_histmaker/251122_dilepton/mz_dilepton_xnormOnly_${x}.hdf5 /ceph/submit/data/user/d/david_w/Unfolding/results_histmaker/251122_mw_unfolding/mw_with_mu_eta_pt_${x}Corr_maxFiles_m1_xnormOnly_${x}.hdf5 -o '/ceph/submit/data/user/d/david_w/Unfolding/rabbit_results/251122_w_z_combined' -n postfsr --fitvar 'ptVGen-absYVGen' 'absEtaGen-ptGen-qGen' --filterProcGroups Wmunu Zmumu --postfix ${x} --npUnc LatticeEigvars
done

for x in matrix_radish dyturbo scetlib_nnlojetN3p1LLN3LO; do
	python scripts/rabbit/setupRabbit.py -i /ceph/submit/data/user/d/david_w/Unfolding/results_histmaker/251122_dilepton/mz_dilepton_xnormOnly_${x}.hdf5 /ceph/submit/data/user/d/david_w/Unfolding/results_histmaker/251122_mw_unfolding/mw_with_mu_eta_pt_${x}Corr_maxFiles_m1_xnormOnly_${x}.hdf5 -o '/ceph/submit/data/user/d/david_w/Unfolding/rabbit_results/251122_w_z_combined' -n postfsr --fitvar 'ptVGen-absYVGen' 'absEtaGen-ptGen-qGen' --filterProcGroups Wmunu Zmumu --postfix ${x} --noTheoryUnc
done

for x in MiNNLO matrix_radish dyturbo scetlib_dyturbo scetlib_dyturboN3p0LL_LatticeNP; do
	# distributions only
	rabbit_fit.py /ceph/submit/data/user/d/david_w/Unfolding/rabbit_results/251122_w_z_combined/Combination_ZMassDileptonWMass_${x}/Combination.hdf5 -o /ceph/submit/data/user/d/david_w/Unfolding/rabbit_results/251122_w_z_combined/Combination_ZMassDileptonWMass_${x}/ --prefitOnly --saveHists --computeHistErrors --computeHistImpacts -m Select ch1 -m Select ch0 -m Project ch0 ptVGen -m Project ch0 -m Project ch0 absYVGen -m Project ch1 ptGen -m Project ch1 absEtaGen -m Project ch1 qGen -m Project ch1 -m Asymmetry ch1 ch1 'qGen:1' 'qGen:0' -m Ratio ch1 ch1 'qGen:1,ptGen:sum,absEtaGen:sum' 'qGen:0,ptGen:sum,absEtaGen:sum' -m Asymmetry ch1 ch1 'qGen:1,ptGen:sum' 'qGen:0,ptGen:sum' -m Asymmetry ch1 ch1 'qGen:1,absEtaGen:sum' 'qGen:0,absEtaGen:sum' -m Ratio ch1 ch0 'qGen:sum,ptGen:sum,absEtaGen:sum' 'ptVGen:sum,absYVGen:sum' --binByBinStatMode full
done
