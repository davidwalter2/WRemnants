# nominal prediction
python scripts/corrections/make_theory_corr.py \
-m /ceph/submit/data/user/d/david_w/WMassAnalysis/histmaker_results/260512_gen_histmaker/w_z_gen_dists_forW.hdf5 \
-g 'scetlib_dyturbo' --proc w -c \
../TheoryCorrections/SCETlib/ct18z_nplambda_n3+0ll/inclusive_Wp_CT18Z_nplambda_N3+0LL_combined.pkl \
../TheoryCorrections/SCETlib/ct18z_nplambda_n3+0ll/inclusive_Wm_CT18Z_nplambda_N3+0LL_combined.pkl \
../TheoryCorrections/SCETlib/ct18z_nplambda_scalevars/inclusive_Wp_CT18Z_nplambda_scalevars_nnlo_sing_combined.pkl \
../TheoryCorrections/SCETlib/ct18z_nplambda_scalevars/inclusive_Wm_CT18Z_nplambda_scalevars_nnlo_sing_combined.pkl \
../TheoryCorrections/DYTURBO/nnlo-scetlibmatch/scalevariations/wplus/results_wp-2d-nnlo-vj-CT18ZNNLO-{scale}-scetlibmatch.txt \
../TheoryCorrections/DYTURBO/nnlo-scetlibmatch/scalevariations/wminus/results_wm-2d-nnlo-vj-CT18ZNNLO-{scale}-scetlibmatch.txt \
--axes Y qT -o '/home/submit/david_w/public_html/WMass/260512_TheoryCorrections' -p 'CT18Z_N3p0LL_N2LO' --minnloh 'nominal_gen'


# PDF variations
python scripts/corrections/make_theory_corr.py \
-m '/ceph/submit/data/user/d/david_w/WMassAnalysis/histmaker_results/260512_gen_histmaker/w_z_gen_dists_forW.hdf5' \
-g 'scetlib_dyturbo' --proc w -c \
'../TheoryCorrections/SCETlib/ct18z_nplambda_pdfvars/inclusive_Wp_CT18Z_nplambda_pdfvars_combined.pkl' \
'../TheoryCorrections/SCETlib/ct18z_nplambda_pdfvars/inclusive_Wm_CT18Z_nplambda_pdfvars_combined.pkl' \
'../TheoryCorrections/SCETlib/ct18z_nplambda_pdfvars/inclusive_Wp_CT18Z_nplambda_pdfvars_nnlo_sing_combined.pkl' \
'../TheoryCorrections/SCETlib/ct18z_nplambda_pdfvars/inclusive_Wm_CT18Z_nplambda_pdfvars_nnlo_sing_combined.pkl' \
'../TheoryCorrections/DYTURBO/nnlo-scetlibmatch/pdfvariations/CT18ZNNLO/wplus/results_wp-2d-nnlo-vj-CT18ZNNLO-member{i}-scetlibmatch.txt' \
'../TheoryCorrections/DYTURBO/nnlo-scetlibmatch/pdfvariations/CT18ZNNLO/wminus/results_wm-2d-nnlo-vj-CT18ZNNLO-member{i}-scetlibmatch.txt' \
--minnloh 'nominal_gen_pdfCT18Z' -p 'CT18Z_N3p0LL_N2LO_pdfvars' --axes Y qT -o '/home/submit/david_w/public_html/WMass/260512_TheoryCorrections/pdfvars'


# PDF AlphaS variations
python scripts/corrections/make_theory_corr.py \
-m '/ceph/submit/data/user/d/david_w/WMassAnalysis/histmaker_results/260512_gen_histmaker/w_z_gen_dists_forW.hdf5' \
-g 'scetlib_dyturbo' --proc w -c \
'../TheoryCorrections/SCETlib/ct18z_nplambda_pdfvars/inclusive_Wm_CT18Z_nplambda_pdfas_pdf_combined.pkl' \
'../TheoryCorrections/SCETlib/ct18z_nplambda_pdfvars/inclusive_Wm_CT18Z_nplambda_pdfas_nnlo_sing_pdf_combined.pkl' \
'../TheoryCorrections/SCETlib/ct18z_nplambda_pdfvars/inclusive_Wp_CT18Z_nplambda_pdfas_pdf_combined.pkl' \
'../TheoryCorrections/SCETlib/ct18z_nplambda_pdfvars/inclusive_Wp_CT18Z_nplambda_pdfas_nnlo_sing_pdf_combined.pkl' \
'../TheoryCorrections/DYTURBO/nnlo-scetlibmatch/pdfvariations/CT18ZNNLO_as/wminus/results_wm-2d-nnlo-vj-CT18ZNNLO_as-member{i}-scetlibmatch.txt' \
'../TheoryCorrections/DYTURBO/nnlo-scetlibmatch/pdfvariations/CT18ZNNLO_as/wplus/results_wp-2d-nnlo-vj-CT18ZNNLO_as-member{i}-scetlibmatch.txt' \
--minnloh 'nominal_gen_pdfCT18ZalphaS002' -p 'CT18Z_N3p0LL_N2LO_pdfas' --axes Y qT -o '/home/submit/david_w/public_html/WMass/260512_TheoryCorrections/pdfas'

