"""Q9C0H9 SRCIN1 (p140Cap). It recruits CSK, which closes adhesion SRC.

Di Stefano et al. 2007 (PMID 17525734, EMBO J; epithelial tumour cell
lines, co-precipitation and kinase assays): p140Cap binds CSK, CSK
activity rises, SRC is phosphorylated on its inhibitory C-terminal
tyrosine and SRC-dependent adhesion signaling, spreading and motility
fall. GO:0061098 IDA rests on that work. p140Cap was first described as
a p130Cas-associated protein (PMID 14657239).

Recruited partner: CSK, as a counted 1:1 complex with SRCIN1. Second
step: the complex phosphorylates the inhibitory tail (human SRC Tyr530)
of active adhesion FAK/SRC units, the l12_met_pxn pool that marks
paxillin and BCAR1 and that CBLC and PDLIM4 also act on. Closed units
leave that pool, so every reader of active FAK/SRC sees less kinase.
One ATP per closure. The complex is retained.

CSK had no stock. It is declared here with its own supply and loss,
and other users import it from this file. CSK reaches membrane SRC
through adaptors. None of the others (PAG1 and paxillin among them) is
resolved in this cell, so unassisted CSK is given no activity on these
units by default. That absorbs an unknown, not a measured zero, and
the coefficient is exposed for comparison.

SRCIN1 is conditional and starts empty. Compare paxillin and BCAR1
marking at equal MET drive across SRCIN1. Illustrative, untested.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter,
    reads_amount, spend,
)
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l12_met_pxn import enzyme
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CskRecruitment(Component):
    source = (
        "Q9C0H9, PMID 17525734. No affinity or fold activation is "
        "converted from the assays. Borrowed: the 1/(U T) capture and "
        "2 T residence used for PDLIM4 on the same units, and the "
        "1/(U² T) per-site transfer scale of l12_met_pxn at unit ATP. "
        "Assumed: no tail dephosphorylation in this pulse, FAK stays "
        "with the closed SRC as in l12_pdlim4."
    )
    adaptor: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    unassisted = parameter(0 / (U * U * T), nonnegative=True)
    pair = cycle(rate=binding * adaptor * kinase,
                 per_cycle=[move(1, adaptor, complexed), spend(1, kinase)])
    part = cycle(rate=release * complexed,
                 per_cycle=[move(1, complexed, adaptor), form(1, kinase)])
    close = cycle(rate=(transfer * complexed + unassisted * kinase) * active * atp,
                  per_cycle=[move(1, active, closed), move(1, atp, adp)],
                  publish_extent=True)


srcin1, csk, complexed, closed = (
    cell.stock(cytosol, name, U) for name in (
        "available_srcin1", "available_csk", "srcin1_csk", "fak_src_tail_py530_closed",
    )
)
route = CskRecruitment(
    adaptor=srcin1, kinase=csk, complexed=complexed, active=enzyme, closed=closed,
    atp=atp_c, adp=adp_c,
).named("l05b_srcin1_csk_src")
parts: tuple[Component, ...] = (
    route,
    synthesis(csk, 0.05 * U / T, source="Assumed supply balancing loss at 1 U. No Translation makes CSK."),
    degradation(csk, 0.05 / T, source="Assumed 20 T lifetime of free CSK."),
    synthesis(srcin1, 0 * U / T, source="Optional SRCIN1 input. No Translation makes it."),
    degradation(srcin1, 0.05 / T, source="Assumed 20 T lifetime of free SRCIN1."),
    Access(pool=csk).named("l05b_csk_access"),
    Access(pool=srcin1).named("l05b_srcin1_access"),
)
start: dict[Stock, Quantity] = {srcin1: 0 * U, csk: 1 * U, complexed: 0 * U, closed: 0 * U}
