from wremnants.utilities import parsing
import matplotlib.pyplot as plt
import rabbit.io_tools
import numpy as np
import mplhep as hep

from wums import logging, output_tools, plot_tools  # isort: skip

from matplotlib.patches import Ellipse
import matplotlib.transforms as transforms

hep.style.use(hep.style.ROOT)


parser = parsing.plot_parser()
parser.add_argument(
    "infile", help="Output file from rabbit, inclusive W and Z cross sections"
)
parser.add_argument(
    "--result",
    default=None,
    type=str,
    help="fitresults key in file (e.g. 'asimov'). Leave empty for data fit result.",
)
parser.add_argument(
    "--config",
    type=str,
    default=None,
    help="Path to config file for style formatting",
)
parser.add_argument(
    "--title",
    default="Rabbit",
    type=str,
    help="Title to be printed in upper left",
)
parser.add_argument(
    "--subtitle",
    default="",
    type=str,
    help="Subtitle to be printed after title",
)

args = parser.parse_args()

logger = logging.setup_logger(__file__, args.verbose, args.noColorLogger)


config = plot_tools.load_config(args.config)

outdir = output_tools.make_plot_dir(args.outpath, eoscp=args.eoscp)

fitresult, meta = rabbit.io_tools.get_fitresult(args.infile, args.result, meta=True)

results = fitresult["mappings"]["CompositeMapping"]

cov = results["hist_postfit_inclusive_cov"].get().values()

channel = results["channels"]

xsecs = []
labels = []
for i, (k, v) in enumerate(channel.items()):
    c = "_".join(k.split("_")[-2:])

    # read event yield and convert to pb
    lumi = meta["meta_info_input"]["channel_info"][c]["lumi"] * 1_000_000
    xsecs.append(v["hist_postfit_inclusive"].get().values()[0] / lumi )

    cov[i,...] = cov[i,...]/lumi**2


    if "qGen:0" in k:
        labels.append(r"W^{-}")
    elif "qGen:1" in k:
        labels.append(r"W^{+}")
    elif (i==0 and k.split("_")[-2] == list(channel.keys())[1].split("_")[-2]) or (i>0 and k.split("_")[-2] == list(channel.keys())[i-1].split("_")[-2]):
        labels.append("W^{\pm}")
    else:
        labels.append("Z")

labels = [rf"\sigma_\mathrm{{{l}}}^\mathrm{{fid}}" for l in labels]
labels = [rf"${l} [\mathrm{{nb}}]$" for l in labels]

xsecs = np.array(xsecs)

def plot_cov_ellipse(ax, mean, cov, n_std=2.0, **kwargs):
    vals, vecs = np.linalg.eigh(cov)
    order = vals.argsort()[::-1]
    vals, vecs = vals[order], vecs[:, order]
    theta = np.degrees(np.arctan2(*vecs[:, 0][::-1]))
    width, height = 2 * n_std * np.sqrt(vals)
    ell = Ellipse(xy=mean, width=width, height=height, angle=theta, **kwargs)
    ax.add_patch(ell)


# Create a 2x2 grid of subplots
fig, axs = plt.subplots(2, 2, figsize=(8, 8))

# Define pairs: (x, y) indices (0-based)
pairs = {
    (0, 0): (1, 2),  # top left: 2 vs 3
    (0, 1): (2, 0),  # top right: 3 vs 1
    (1, 0): (1, 0),  # bottom left: 2 vs 1
    (1, 1): (3, 0),  # bottom right: 4 vs 1
}

# Plot each pair in the appropriate panel
for (i, j), (x_idx, y_idx) in pairs.items():
    ax = axs[i, j]
    x = xsecs[x_idx]
    y = xsecs[y_idx]
    ax.plot(x, y, color="black", marker="x")

    # Extract 2x2 covariance for the pair
    subcov = cov[np.ix_([x_idx, y_idx], [x_idx, y_idx])]
    submean = [np.mean(x), np.mean(y)]

    plot_cov_ellipse(ax, submean, subcov, edgecolor='red', facecolor='none', lw=2)

    # Label axes
    if i == 1:  # bottom row
        ax.set_xlabel(labels[x_idx])
    if j == 0:  # left column
        ax.set_ylabel(labels[y_idx])

    # Move top x-axis for top row
    if i == 0 and j==1:
        ax.xaxis.set_label_position('top')
        ax.xaxis.tick_top()
        ax.set_xlabel(labels[x_idx])

    # Move right y-axis for right column
    if j == 1:
        ax.yaxis.set_label_position('right')
        ax.yaxis.tick_right()
        ax.set_ylabel(labels[y_idx])


plot_tools.add_cms_decor(
    axs[0,0], args.cmsDecor, data=True, lumi=lumi, loc=args.logoPos
)

outfile = f"w_z_xsecs_2D_{args.postfix}"
if args.subtitle == "Preliminary":
    outfile += "_preliminary"

plot_tools.save_pdf_and_png(outdir, outfile)

analysis_meta_info = None
if meta is not None:
    if "meta_info_input" in meta:
        analysis_meta_info = {
            "RabbitOutput": meta["meta_info"],
            "AnalysisOutput": meta["meta_info_input"]["meta_info"],
        }
    else:
        analysis_meta_info = {"AnalysisOutput": meta["meta_info"]}

output_tools.write_index_and_log(
    outdir,
    outfile,
    args=args,
)
