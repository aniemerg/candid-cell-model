"""A ZGPAT-dependent promoter state reserves shared nuclear NuRD.

Q8N5A5 IDA 541794 and 541934. PMID 19644445 reports NuRD recruitment
to the human EGFR promoter by ZIP. Model only transcriptional occupancy.
The repressor is supplied as a closed cohort of binding units. Assume
one NuRD unit per blocked promoter and no simultaneous action of that
unit on the pooled K27 substrate. Existing l07_pwwp2a owns turnover.

Supply 0.01 U free EGFR promoter, from background Pol II weight in the
same convention as l04_mnt. Compare with and without 1 U ZGPAT. Follow
cumulative messages and nucleus-wide free NuRD. No receptor output is
inferred. The reference omits this target-specific allocation.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus, nurd


class ZipCapture(Component):
    source = (
        "PMID 19644445. Lump successive promoter binding and NuRD recruitment "
        "with a 1 T unit-input time and 2 T residence as in MNT repression."
    )
    factor: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = cycle(
        rate=capture * factor * partner * available,
        per_cycle=[spend(1, factor), spend(1, partner), spend(1, available), form(1, occupied)],
    )
    detach = cycle(
        rate=release * occupied,
        per_cycle=[spend(1, occupied), form(1, available), form(1, partner), form(1, factor)],
    )


class EgfrTemplate(MNTTemplate):
    source = "Q8N5A5. Assume occupied loci surrender their weight to background transcription."


zgpat = cell.stock(nucleus, "free_zgpat", U)
available = cell.stock(nucleus, "available_egfr_promoter", U)
occupied = cell.stock(nucleus, "zgpat_nurd_egfr_promoter", U)
message = cell.stock(cytosol, "egfr_mrna", U)
inactive = cell.stock(cytosol, "inactive_egfr_mrna", U)
start: dict[Stock, Quantity] = {s: 0 * U for s in (zgpat, available, occupied, message, inactive)}
binding = ZipCapture(factor=zgpat, partner=nurd, available=available, occupied=occupied)
template = EgfrTemplate(
    productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
    available=available, message=message,
)
parts: tuple[Component, ...] = (
    binding, template, tr.MessageDecay(message=message, inactive=inactive).named("egfr_decay"),
    # ZGPAT repression here and the TFAP2C dimer of l04_egfr_tfap2c both
    # draw the vacant promoter, so its one policy sits here with the owner.
    RemodelerAccess(pool=available).named("available_egfr_promoter_access"),
)
