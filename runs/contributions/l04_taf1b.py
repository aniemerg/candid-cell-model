"""R-HSA-5211239, PMC4449194. Human mitotic repression involves
CDK1:cyclin B phosphorylation of TAF1C Thr852 and SIRT1-dependent
TAF1B deacetylation. Treat ready SL1 slots as bearing TAF1B K438ac
and K443ac. Only the optional mitotic kinase opens this branch.
Reserve the matched promoter opportunity through a transient pT852
state, with no claim of continued DNA contact. Track acetyl counts
without assigning order. Assume a short mitotic entry window before
CDC14B and PCAF restoration. Complete repression is terminal here.

Compare matched CDK1:cyclin B pulses with different available SIRT1
for fully repressed slots, NAD salvage and acetyl-ADPR production.
Each reserved slot retains one phosphate. One NAD per acetyl removed.
Nucleotide exchange with cytosol rapid for kinase, nuclear NAD local.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions import l06_ireb2 as mitotic, l07_sirt1 as eraser, l07_sl1 as pol
from runs.nuclear_inventory import cell, nucleus


class Sl1Phosphorylation(Component):
    source = "Borrow IRP2 CDK1 rate of 1/(U² T) for this conditional marking step."
    kinase: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    phosphorylated: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    mark = cycle(rate=transfer * kinase * ready * atp,
                 per_cycle=[move(1, ready, phosphorylated), move(1, atp, adp)], publish_extent=True)


class Taf1bReset(eraser.H4K16Turnover):
    source = "Borrow 0.5/(U² T) SIRT1 H4 rate for each acetyl removal, water buffered."


double, single, repressed = (
    cell.stock(nucleus, label, U) for label in (
        "sl1_pt852_taf1b_ac2", "sl1_pt852_taf1b_ac1", "sl1_pt852_taf1b_deacetylated",
    )
)
parts: tuple[Component, ...] = (
    Sl1Phosphorylation(kinase=mitotic.pair, ready=pol.sl1_ready, phosphorylated=double,
                       atp=mitotic.atp_c, adp=mitotic.adp_c),
    *(Taf1bReset(enzyme=eraser.sirt1, modified=before, available=after, cofactor=eraser.nad,
                 released=eraser.nicotinamide, acetyl_product=eraser.acetyl_adpr).named(name)
      for name, before, after in (("taf1b_first", double, single), ("taf1b_second", single, repressed))),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (double, single, repressed)}
