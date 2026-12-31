from itertools import combinations

import hist
import matplotlib as mpl
import numpy as np
from matplotlib import cm
from matplotlib.colors import LogNorm

from wremnants.utilities import common, parsing
from wremnants.utilities.styles import styles
from wremnants.production import theory_corrections
from wums import boostHistHelpers as hh
from wums import logging, output_tools, plot_tools

parser = parsing.plot_parser()

args = parser.parse_args()
logger = logging.setup_logger(__file__, args.verbose, args.noColorLogger)

theory_corr = "scetlib_dyturbo_CT18Z_N3p0LL_N2LO"#_pdfvars"
corr_dict_old = theory_corrections.load_corr_helpers(
    ["ZmumuPostVFP"], [theory_corr], make_tensor=False, base_dir="/work/submit/david_w/WRemnants_dev/wremnants-data/data/TheoryCorrections/"
)

theory_corr_new = theory_corr
corr_dict_new = theory_corrections.load_corr_helpers(
    ["Zmumu"], [theory_corr_new], make_tensor=False, base_dir="wremnants-data/data/TheoryCorrections/"
)

h_old = corr_dict_old["ZmumuPostVFP"][theory_corr][{"charge":0, "Q":0}]
h_new = corr_dict_new["Zmumu"][theory_corr_new][{"charge":0, "Q":0}]

# plot corrections in slices of |Y|
for ibin, bin in enumerate(h_old.axes["absY"]):

    subdir = f"{bin[0]}To{bin[1]}"

    outdir = output_tools.make_plot_dir(args.outpath, subdir)

    # plot corrections for each variation
    for isyst, syst in enumerate(h_old.axes["vars"]):
        logger.debug(f"Now at syst {syst}")

        if isinstance(h_old.axes["vars"], hist.axis.StrCategory):
            sel = {"vars":syst, "absY":ibin}
        else:
            sel = {"vars": isyst, "absY":ibin}

        hi_old = h_old[sel]
        hi_new = h_new[sel]

        fig, ax, ratio_ax = plot_tools.figureWithRatio(
            hi_old,
            xlabel="qT",
            ylabel="Correction",
            automatic_scale=False,
            width_scale=1.2,
            ylim=(0.8, 1.2),#(ymin, ymax),
            xlim=(0,100),#(xmin, xmax),
            rlabel="Old/New",
            rrange=(0.9, 1.1)
        )

        ax0 = ratio_ax[0]

        ax.stairs(hi_old.values(), hi_old.axes.edges[0], color="red", label="Old")
        ax.stairs(hi_new.values(), hi_new.axes.edges[0], color="blue", linestyle="dashed", label="New")

        # if ratio:
        #     ax.plot(
        #         [min(xedges), max(xedges)], [1, 1], color="black", linestyle="--", zorder=-1
        #     )

        # NUM_COLORS = max(1, len(h1ds) - 2)

        # for i, h1d in enumerate(h1ds):
        #     y = h1d.values(flow=flow)

        #     ax.stairs(y, xedges, color=colors((i - 0.5) / NUM_COLORS), label=labels[i])

        #     if uncertainty_bands:
        #         err = np.sqrt(h1d.variances(flow=flow))
        #         ax.bar(
        #             x=xedges[:-1],
        #             height=2 * err,
        #             bottom=y - err,
        #             width=np.diff(xedges),
        #             align="edge",
        #             linewidth=0,
        #             alpha=0.3,
        #             color=colors(i),
        #             zorder=-1,
        #         )

        ax.text(
            0.03,
            0.97,
            f"{bin[0]}<|Y|<{bin[1]}",
            transform=ax.transAxes,
            # fontsize=30,
            verticalalignment="top",
            horizontalalignment="left",
        )
        ax.text(
            0.03,
            0.88,
            syst,
            transform=ax.transAxes,
            # fontsize=30,
            verticalalignment="top",
            horizontalalignment="left",
        )

        edges_old = hi_old.axes[0].edges
        edges_new = hi_new.axes[0].edges
        combined_edges = np.unique(np.sort(np.concatenate([edges_old, edges_new])))

        def broadcast_to_edges(h, new_edges):
            # Find which bin of the original histogram each new bin center belongs to
            new_centers = (new_edges[:-1] + new_edges[1:]) / 2
            indices = h.axes[0].index(new_centers)
            
            # Return the values at those indices
            return h.values()[indices]

        # Broadcast both to the common grid
        vals_old_up = broadcast_to_edges(hi_old, combined_edges)
        vals_new_up = broadcast_to_edges(hi_new, combined_edges)

        ratio_values = np.divide(
            vals_old_up, 
            vals_new_up, 
            out=np.zeros_like(vals_old_up), 
            where=vals_new_up != 0
        )

        # common_axis = hist.axis.Variable(combined_edges, name="qT")

        # fine_centers = hi_old.axes[0].centers
        # new_indices = hi_new.axes[0].index(fine_centers)
        # denominators = hi_new.values()[new_indices]

        # ratio_values = np.divide(
        #     hi_old.values(), 
        #     denominators, 
        #     out=np.zeros_like(hi_old.values()), 
        #     where=denominators != 0
        # )

        ax0.plot([0,100], [1,1], color="grey", linestyle="dashed")
        ax0.stairs(ratio_values, combined_edges, color="black")

        plot_tools.addLegend(ax, ncols=1)

        plot_tools.add_cms_decor(
            ax,
            args.cmsDecor,
            data=False,
            lumi=None,
            loc=args.logoPos,
        )

        outfile = f"hist_{syst}"
        if args.postfix:
            outfile += f"_{args.postfix}"
        plot_tools.save_pdf_and_png(outdir, outfile)
        output_tools.write_index_and_log(outdir, outfile, args=args)

        # break
    # break
