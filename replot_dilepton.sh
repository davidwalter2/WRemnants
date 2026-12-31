#!/bin/bash
cd /work/submit/david_w/WRemnants

SHAPES='/scratch/submit/cms/dwalter/rabbit_results//260203_unfolding/w_z/Combination_ZMassDileptonWMass_iteration21//Combination_ZMassDileptonWMass/fitresults_shapes.hdf5'
OUT='/home/submit/david_w/public_html/Unfolding/260210_w_z_postFSR/unregularized_v2/mw_dilepton_theoryfit_CT18Z/'
CONFIG='wremnants/utilities/styles/styles.py'

# postfit ptGen (ch1)
rabbit/bin/rabbit_plot_hists.py "$SHAPES" -o "$OUT" --extraTextLoc '0.05' '0.35' --title CMS --subtitle Preliminary --config "$CONFIG" -m Project ch1 ptGen --invertAxes --titlePos 1 --legPos 'upper right' --legCols 1 --dataName 'Unfolded data' --yscale '1.2' --ylabel '$d\sigma (pb)$' --varName massShiftW100MeV --varLabel '$m_\mathrm{W} \pm 11.8\,MeV$' --varColor magenta --dataCovariance --upperPanelUncertainty --lowerLegPos 'lower left' --lumi '16.8'

# prefit ptGen (ch1)
rabbit/bin/rabbit_plot_hists.py "$SHAPES" -o "$OUT" --extraTextLoc '0.05' '0.35' --title CMS --subtitle Preliminary --config "$CONFIG" -m Project ch1 ptGen --invertAxes --titlePos 1 --legPos 'upper right' --legCols 2 --yscale '1.2' --ylabel '$d\sigma (pb)$' --varName massShiftW100MeV --varLabel '$m_\mathrm{W} \pm 11.8\,MeV$' --varColor magenta --dataCovariance --upperPanelUncertainty --lowerLegPos 'lower left' --prefit --dataName 'Unfolded data' --prefit --lumi '16.8'

# postfit absEtaGen (ch1)
rabbit/bin/rabbit_plot_hists.py "$SHAPES" -o "$OUT" --extraTextLoc '0.05' '0.35' --legCols 2 --lowerLegPos 'lower right' --title CMS --subtitle Preliminary --config "$CONFIG" -m Project ch1 absEtaGen --invertAxes --titlePos 1 --legPos 'upper right' --legCols 1 --yscale '1.25' --ylabel '$d\sigma (pb)$' --upperPanelUncertaintyBand --dataCovariance --dataName 'Unfolded data' --lumi '16.8'

# prefit absEtaGen (ch1)
rabbit/bin/rabbit_plot_hists.py "$SHAPES" -o "$OUT" --extraTextLoc '0.05' '0.35' --legCols 2 --lowerLegPos 'lower right' --title CMS --subtitle Preliminary --config "$CONFIG" -m Project ch1 absEtaGen --invertAxes --titlePos 1 --legPos 'upper right' --legCols 2 --yscale '1.25' --ylabel '$d\sigma (pb)$' --upperPanelUncertaintyBand --dataCovariance --dataName 'Unfolded data' --prefit --lumi '16.8'

# postfit ptGen absEtaGen (ch1)
rabbit/bin/rabbit_plot_hists.py "$SHAPES" -o "$OUT" --extraTextLoc '0.05' '0.35' --title CMS --subtitle Preliminary --config "$CONFIG" -m Project ch1 ptGen absEtaGen --titlePos 1 --legPos 'upper right' --legCols 2 --yscale '1.2' --ylabel '$d\sigma (pb)$' --varName massShiftW100MeV --varLabel '$m_\mathrm{W} \pm 11.8\,MeV$' --varColor magenta --dataCovariance --upperPanelUncertainty --lowerLegPos 'lower left' --customFigureWidth 3 --dataName 'Unfolded data' --lumi '16.8'

# prefit ptGen absEtaGen (ch1)
rabbit/bin/rabbit_plot_hists.py "$SHAPES" -o "$OUT" --extraTextLoc '0.05' '0.35' --title CMS --subtitle Preliminary --config "$CONFIG" -m Project ch1 ptGen absEtaGen --titlePos 1 --legPos 'upper right' --legCols 2 --yscale '1.2' --ylabel '$d\sigma (pb)$' --varName massShiftW100MeV --varLabel '$m_\mathrm{W} \pm 11.8\,MeV$' --varColor magenta --dataCovariance --upperPanelUncertainty --lowerLegPos 'lower left' --prefit --customFigureWidth 3 --dataName 'Unfolded data' --lumi '16.8'

# re-run BaseMapping postfit with --titlePos 0, adding --dataCovariance
rabbit/bin/rabbit_plot_hists.py "$SHAPES" -o "$OUT" --extraTextLoc '0.65' '0.8' --legCols 2 --lowerLegPos 'lower right' --title CMS --subtitle Preliminary --config "$CONFIG" -m BaseMapping --invertAxes --titlePos 0 --legPos 'upper right' --legCols 2 --ylabel '$d\sigma (pb)$' --customFigureWidth 3 --lowerLegPos 'upper left' --dataCovariance --lumi '16.8'

# data covariance BaseMapping with qGen selection
rabbit/bin/rabbit_plot_cov.py "$SHAPES" -o "$OUT" --dataCovariance -m BaseMapping --selectionAxes qGen --config "$CONFIG" --titlePos 0 --title CMS --subtitle Preliminary --correlation

# postfit covariance BaseMapping (was using _cov.hdf5 before; cov now in shapes.hdf5)
rabbit/bin/rabbit_plot_cov.py "$SHAPES" -o "$OUT" --dataCovariance -m BaseMapping --selectionAxes qGen --config "$CONFIG" --titlePos 0 --title CMS --subtitle Preliminary --correlation

# postfit covariance Project
rabbit/bin/rabbit_plot_cov.py "$SHAPES" -o "$OUT" --dataCovariance -m Project --selectionAxes --config "$CONFIG" --titlePos 0 --title CMS --subtitle Preliminary --correlation
