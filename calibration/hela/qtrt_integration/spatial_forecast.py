"""Predict the TEMPOmap readout without identifying a linear slope with an export hazard."""

from pathlib import Path
import sys

import numpy as np
from scipy.linalg import expm, solve

from ..measures import write
from .rna_timing import generator
from .simulations import GENES, REFERENCE_RNA

# Ren et al., Nat Methods 2023, doi:10.1038/s41592-023-01829-8.
# Fit nuclear reads / total reads against chase time in hours, with
# intercept. A labeled precursor is recruited in a one-hour pulse.
HOURS = np.array([0, 1, 2, 4, 6])


def forecasts():
    cell = REFERENCE_RNA.pulse(before_dose=True)
    process = cell.config.qtrt_rna
    g = cell.context.growth
    for j, gene in enumerate(GENES):
        A, b, c, _ = generator(process, j, g)
        loss = cell.program.messages.loss[cell.indices[gene]] + g
        M = np.zeros((len(A) + 1, len(A) + 1))
        M[:-1, :-1] = A
        M[-1, :-1] = c
        M[-1, -1] = -loss
        # Constant unit influx of label for 1 h then no new label. Total
        # flux cancels in the fraction. Unlabeled RNA continues to enter.
        steady = solve(-M, np.r_[b, 0.0])
        pulse = steady - expm(M) @ steady
        chase = np.array([expm(t * M) @ pulse for t in HOURS])
        for stage in ("precursor", "mature", "elongating"):
            k = process.stages.index(stage)
            nuclear = chase[:, k:-1].sum(axis=1)
            fraction = nuclear / (nuclear + chase[:, -1])
            slope, intercept = np.polyfit(HOURS, fraction, 1)
            yield dict(
                gene=gene,
                first_counted_state=stage,
                forecast_lambda_per_h=-slope,
                intercept=intercept,
                **{f"nuclear_{t}h": value for t, value in zip(HOURS, fraction, strict=True)},
            )


if __name__ == "__main__":
    write(Path(sys.argv[1]), forecasts())
