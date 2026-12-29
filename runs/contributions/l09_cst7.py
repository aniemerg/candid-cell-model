"""Cystatin F takes lysosomal cathepsins H and L out of service.

P09668 with CST7, PMID 22365146 (Magister et al. 2012, Eur J Cell Biol,
human dendritic cells and purified proteins): cystatin F sits in
endosomal and lysosomal vesicles, the full-length monomer inhibits cathepsin
S twelve times better than the N-terminally processed monomer, and no
significant difference between the two forms was seen for cathepsins L, H
and X. Both monomer forms are potent inhibitors of cathepsin L. The GO row
carries cysteine-type peptidase activity for CTSH from that study.

The cell holds mature CTSH in l09_ctsh, which frees leucine from the TAPL
peptide and the TPP1 triplet for SLC38A9, and mature lysosomal CTSL in
l09_lrp2_tcn2, which breaks down the TCN2 carrier to release B12. Neither
had an inhibitor. Add one lysosomal cystatin F monomer pool that binds either
enzyme reversibly in a 1:1 complex, as l12_csta does for cytosolic CTSL, so a
cystatin F pulse lowers lysosomal leucine recovery and B12 release together
and the two cathepsins compete for the inhibitor.

Cathepsin S has no stock here, so the twelve-fold difference between the two
monomer forms is not represented and one pooled monomer stands for both. That
difference is unknown for these two enzymes rather than absent. Cystatin F
starts at zero, so the default cell is unchanged. Compare released leucine and
free B12 across cystatin F inputs at equal enzyme supply. Implemented, not
exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l09_ctsh import enzyme as ctsh
from runs.contributions.l09_lrp2_tcn2 import ctsl
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CystatinBinding(Component):
    source = (
        "PMID 22365146 for the inhibitor, its compartment and both targets. "
        "The paper's inhibition constants were not read, so assume tight 1:1 "
        "occupancy with 1/(U T) capture, the lysosomal encounter scale of "
        "this cell, and the slow 0.01/T escape of l12_csta, with no molar "
        "conversion. Equal rates for the two enzymes follow the paper's "
        "finding of no form dependence for either, not a measured equality. "
        "A bound enzyme does no catalysis and keeps the first-order loss of "
        "its own file only while free; loss while complexed is not resolved."
    )
    free: Stock = reads_amount(U)
    inhibitor: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.01 / T, nonnegative=True)
    bind = cycle(rate=capture * free * inhibitor,
                 per_cycle=[move(1, free, complexed), spend(1, inhibitor)], publish_extent=True)
    escape = cycle(rate=off * complexed,
                   per_cycle=[move(1, complexed, free), form(1, inhibitor)])


class InhibitorAccess(Component):
    source = "Both cathepsins draw on the same free monomer above a finite ceiling."
    monomer: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    sharing = share(monomer, capacity=ceiling * monomer, grant=proportional)


monomer = cell.stock(lysosome, "lysosomal_cystatin_f_monomer", U)
with_ctsh = cell.stock(lysosome, "cystatin_f_ctsh", U)
with_ctsl = cell.stock(lysosome, "cystatin_f_ctsl", U)
# Both cathepsins keep their declarations, starting amounts, policies, supply
# and loss in their own files.
parts: tuple[Component, ...] = (
    InhibitorAccess(monomer=monomer),
    CystatinBinding(free=ctsh, inhibitor=monomer, complexed=with_ctsh).named("l09_cst7_ctsh"),
    CystatinBinding(free=ctsl, inhibitor=monomer, complexed=with_ctsl).named("l09_cst7_ctsl"),
    synthesis(monomer, 0 * U / T, source="Optional cystatin F cohort, as for the other inhibitors."),
    degradation(monomer, 0.1 / T, source="Borrow the 10 T lysosomal lifetime of these cathepsins."),
)
# Each complex counts one cystatin F and one cathepsin of that kind.
start: dict[Stock, Quantity] = {s: 0 * U for s in (monomer, with_ctsh, with_ctsl)}
