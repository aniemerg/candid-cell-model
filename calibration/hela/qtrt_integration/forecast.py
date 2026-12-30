"""A separate readout of post-transcriptional timing, frozen before release.

Müller et al. 2024, doi:10.1371/journal.pcbi.1012059, Fig 1 and S1/S3
tables. Fractionated HeLa-S3 SLAM-seq follows polyadenylated 3′ ends.
Predict the time for half of an initially old, balanced nuclear inventory
to be replaced. This need not be a single-exponential residence time.
"""

from math import log
from pathlib import Path
import sys

import numpy as np
from scipy.linalg import expm
from scipy.optimize import brentq

from runs.hela.qtrt_rna import GENES
from ..measures import write
from .simulations import REFERENCE_RNA

TIMES_MIN = (0, 15, 30, 45, 60, 90, 120, 180)


def forecasts():
    # Use exactly the precursor transitions seen by the whole cell,
    # at fixed reference growth. For each gene construct the linear
    # generator for previously present, unlabeled RNA from those fluxes.
    cell = REFERENCE_RNA.pulse(before_dose=True)
    process = cell.config.qtrt_rna
    g = cell.context.growth
    starts = cell.transit_stocks(cell.start)
    no_new_old = np.zeros(len(GENES))
    for j, gene in enumerate(GENES):
        i = cell.indices[gene]
        generator = []
        for pos in range(process.shape[1]):
            old = np.zeros(process.shape)
            old[j, pos] = 1.0
            f = process.flux(old, no_new_old, g)
            generator.append(f.dstate_copies_h[j])
        A = np.array(generator).T
        for stage in ("mature", "precursor"):
            # An RNA newly passing the observation boundary is counted
            # as new. Do not include the upstream transcription waits.
            k = process.stages.index(stage)
            initial = starts[j, k:]

            def replaced(minutes):
                remaining = expm(A[k:, k:] * (minutes / 60)) @ initial
                return 1.0 - remaining.sum() / initial.sum()

            yield dict(
                gene=gene,
                first_counted_state=stage,
                reference_growth_h_inv=g,
                nuclear_copies=initial.sum(),
                nuclear_replacement_half_min=brentq(lambda t: replaced(t) - 0.5, 0, 180),
                cytosolic_apparent_half_min=60 * log(2) / (cell.program.messages.loss[i] + g),
                **{f"new_{t}min": replaced(t) for t in TIMES_MIN},
            )


if __name__ == "__main__":
    write(Path(sys.argv[1]), forecasts())
