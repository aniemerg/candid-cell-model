"""Partition a DNAJC12 cohort by SCAF4/8 occupancy on elongating Pol II.

Q9UPN6 phosphorylated CTD binding. Human SCAF4/8 study (Cell 2019,
PII S009286741930457X, Fig 5C) supports dual Ser2P/Ser5P preference and
DNAJC12 alternative ends. Data concern joint loss. PMID 31104839 supports redundant suppression.
Assume mutually exclusive binding to one effective site per polymerase, with half of unoccupied completions choosing the longer
form and all occupied completions doing so. CDK13 labels report Ser2P
only and CDK7 labels in l04b_cdk7_ser5 report Ser5P, so the dual-marked
cohort is now their independent-marks estimate over the productive pool
rather than an assumed half of the Ser2P cohort. Independence of the two
marks on one tail remains assumed.

Use 0.01 U of background locus weight. Assume unbiased Pol II sampling,
equal binding and completion times, one effective site and unit encounter scales.
Count cumulative RNA ends without inferring protein isoforms or output.
"""
from cellmodel import Component, Quantity, Stock, T, U, external, flow, parameter, reads_amount
from runs import accessibility as ac
from runs.contributions import l04b_cdk7_ser5 as ser5p, l07_cdk13 as ctd, transcription as tx
from runs.nuclear_inventory import cell, nucleus


class CTDReader(Component):
    source = (
        "Q9UPN6. Recycle each reader by dissociation and polymerase exit. "
        "The dual-marked cohort was an assumed half of the Ser2P cohort "
        "until l04b_cdk7_ser5 gave the cell a real Ser5P cohort; it is now "
        "the independent-marks estimate from both cohorts and the "
        "productive pool, so this reader responds to CDK7 as well as CDK13."
    )
    free: Stock = reads_amount(U)
    labeled: Stock = reads_amount(U)
    five: Stock = reads_amount(U)
    productive: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    competing: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = flow(
        source=free, target=occupied,
        rate=binding * free * ctd.unlabelled.of(
            ser5p.dual_marked.of(labeled, five, productive), occupied + competing),
    )
    leave = flow(source=occupied, target=free, rate=(release + ac.elongation.turnover) * occupied)


class EndSelection(Component):
    source = "Cell 2019 Fig 5C. SCAF occupancy redistributes a fixed DNAJC12 completion share."
    productive: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    alternate: Stock = reads_amount(U)
    actb: Stock = reads_amount(U)
    aldh2: Stock = reads_amount(U)
    early: Stock = reads_amount(U)
    distal: Stock = reads_amount(U)
    weight = parameter(0.01 * U, nonnegative=True)
    _share = ac.elongation.turnover * weight / (actb + aldh2 + 1 * U)
    _unbound = ctd.unlabelled.of(productive, occupied + alternate)
    proximal = flow(
        source=external("implicit_nucleotides"), target=early, rate=_share * _unbound / 2,
    )
    long = flow(
        source=external("implicit_nucleotides"), target=distal,
        rate=_share * (productive - _unbound / 2),
    )


free = cell.stock(nucleus, "free_scaf8", U)
bound = cell.stock(nucleus, "scaf8_dual_ctd", U)
early = cell.stock(nucleus, "dnajc12_early_ends", U)
distal = cell.stock(nucleus, "dnajc12_distal_ends", U)
scaf4 = cell.stock(nucleus, "free_scaf4", U)
alternate = cell.stock(nucleus, "scaf4_dual_ctd", U)
reader = CTDReader(free=free, labeled=ctd.labelled, five=ser5p.labelled, productive=ac.productive,
                   occupied=bound, competing=alternate).named("scaf8_reader")
backup = CTDReader(free=scaf4, labeled=ctd.labelled, five=ser5p.labelled, productive=ac.productive,
                   occupied=alternate, competing=bound).named("scaf4_reader")
# At equal labeling vary free SCAF4 and follow SCAF8 protection from
# CTDP1. Assume only SCAF8 protects. Each reader total is closed and
# early plus distal flux remains the fixed DNAJC12 completion share.
selection = EndSelection(
    productive=ac.productive, occupied=bound, alternate=alternate, actb=tx.actb_available,
    aldh2=tx.aldh2_available, early=early, distal=distal,
)
parts: tuple[Component, ...] = (reader, backup, selection)
start: dict[Stock, Quantity] = {scaf4: 1 * U, alternate: 0 * U, free: 1 * U, bound: 0 * U, early: 0 * U, distal: 0 * U}

