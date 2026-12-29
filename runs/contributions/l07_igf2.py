"""Read the H19 insulator as a conditional maternal IGF2 transcription gate.

R-HSA-9944423. PMID 16949368 links loss of CHD8-dependent insulation
to reactivation of maternal IGF2 in cultured cells. Select a P3-using
context (promoter-specific imprinting, doi:10.1038/371714a0). Choosing
leader 3 for this increment is an assumption, not an isoform measurement
in the CHD8 study. Paternal and other promoter outputs remain external.

Start with 0.001 U maternal boundary weight from residual transcription
already occupied by CTCF and CHD8. Compare retention and release at
equal IGF2BP2 and IGF2BP3. A vacant or CTCF-only site gains the same
weight, a fully occupied site contributes none. The three states sum to
the supplied weight. New messages add to free plus both bound L3 forms
and feed existing ribosome loading. Preserve the short stable RNA window.
"""
from cellmodel import Component, Quantity, Stock
from runs import accessibility as ac
from runs.contributions import transcription as tx
from runs.contributions.l04_igf2bp2 import message
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l07_ctcf_chd8 import site, bound


class MaternalOutput(MNTTemplate):
    source = (
        "Assume binary enhancer access and one exported leader-3 RNA "
        "per weighted Pol II completion using the MNT unit background."
    )


parts: tuple[Component, ...] = tuple(
    MaternalOutput(productive=ac.productive, actb=tx.actb_available,
                   aldh2=tx.aldh2_available, available=s, message=message
                   ).named(f"maternal_igf2_{state}")
    for state, s in (("vacant", site), ("ctcf_only", bound))
)
start: dict[Stock, Quantity] = {}
