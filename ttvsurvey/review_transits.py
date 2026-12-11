"""Render every timed transit of the automated vetting survivors from cached photometry."""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np
import pandas as pd

from ttvsurvey import lightcurves
from ttvsurvey.config import BTJD_OFFSET, RESULTS_DIR
from ttvsurvey.step_timing import ephemeris


EVENTS_PER_PAGE = 5


def write_epoch_index(events, path):
    positions = np.arange(len(events))
    index = events.loc[:, ["planet_id", "epoch", "sector", "tc_bjd", "oc_min", "depth", "duration_h",
                           "snr", "spot_assessed", "flare_assessed", "updated_quality_flags"]].copy()
    index.insert(1, "pdf_page", positions // EVENTS_PER_PAGE + 1)
    index.insert(2, "row_on_page", positions % EVENTS_PER_PAGE + 1)
    index.insert(index.columns.get_loc("oc_min"), "timing_error_min", events.tc_err * 1440)
    index.to_csv(path, index=False)


def run():
    os.environ[lightcurves.CACHE_ONLY] = "1"
    leads = pd.read_csv(RESULTS_DIR / "review_table.csv")
    epochs = pd.read_csv(RESULTS_DIR / "activity_review/epochs.csv")
    inventory = pd.read_csv(RESULTS_DIR / "inventory_young.csv")
    folder = RESULTS_DIR / "figures"
    folder.mkdir(exist_ok=True)
    for lead in leads.loc[leads.vetting_pass.eq(True)].itertuples():
        events = epochs.loc[epochs.planet_id.eq(lead.planet_id)].sort_values("epoch")
        if len(events) != lead.n_timed or events.epoch.duplicated().any():
            raise ValueError(f"Unexpected archived epoch count for {lead.planet_id}")
        siblings = inventory.loc[inventory.tic_id.eq(lead.tic_id)].drop_duplicates("planet_id")
        masks = [ephemeris(row) for _, row in siblings.iterrows()]
        primary = lightcurves.fetch(lead.tic_id, lead.author)
        panels = [(lead.author + " pipeline flux", primary, primary.flux),
                  (lead.author + " flattened", primary, lightcurves.detrend(primary, masks, lead.duration_h / 24))]
        for author in lightcurves.AUTHORS:
            if author == lead.author:
                continue
            if (lightcurves.CACHE / f"TIC{lead.tic_id}_{author}.npz").is_file():
                other = lightcurves.fetch(lead.tic_id, author)
                panels.append((author + " pipeline flux", other, other.flux))
        path = folder / (lead.planet_id + "_transits.pdf")
        with PdfPages(path.with_suffix(".tmp")) as pdf:
            for start in range(0, len(events), EVENTS_PER_PAGE):
                visits = events.iloc[start:start + EVENTS_PER_PAGE]
                fig, axes = plt.subplots(len(visits), len(panels), figsize=(3.7*len(panels), 2.05*len(visits)+1.5),
                                         squeeze=False, layout="constrained")
                fig.suptitle(f"{lead.planet_id}   ·   TIC {lead.tic_id}\n"
                             "Hours from catalog mid-transit (dotted). Green line marks the SPOC fitted time.")
                for col, (title, lc, flux) in enumerate(panels):
                    axes[0, col].set_title(title, fontsize=10)
                    for ax, event in zip(axes[:, col], visits.itertuples()):
                        center = lead.ref_t0_bjd - BTJD_OFFSET + event.epoch * lead.ref_period
                        fitted = (event.tc_bjd - BTJD_OFFSET - center)*24
                        hours = (lc.time-center)*24
                        width = max(2*lead.duration_h, abs(fitted)+lead.duration_h)
                        keep = (lc.sector == event.sector) & (abs(hours) <= width) & np.isfinite(flux)
                        ax.axvline(0, color="0.35", ls=":", lw=1)
                        ax.axvline(fitted, color="#18805c", lw=1)
                        if keep.any():
                            ax.scatter(hours[keep], 1000*(flux[keep]/np.median(flux[keep])-1),
                                       s=4, alpha=.65, color="#293f55", rasterized=True)
                        else:
                            ax.text(.5, .15, "No retained cadences", transform=ax.transAxes, ha="center")
                        ax.set_xlim(-width, width)
                        ax.tick_params(labelsize=8)
                        if col == 0:
                            ax.set_ylabel(f"Epoch {int(event.epoch)} · S{int(event.sector)}\nFlux [ppt]", fontsize=9)
                fig.supxlabel("Time [hours]     ·     Flux relative to each panel's median")
                pdf.savefig(fig)
                plt.close(fig)
        path.with_suffix(".tmp").replace(path)
        write_epoch_index(events, RESULTS_DIR / "activity_review" / f"{lead.planet_id}_epochs.csv")


if __name__ == "__main__":
    run()
