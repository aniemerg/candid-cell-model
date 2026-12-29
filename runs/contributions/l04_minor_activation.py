"""Carry the minor RNA cohort through ATP-dependent priming and excision.

R03 CPX-26509 (physical evidence ECO:0000353) identifies activated minor
spliceosomes. Human cryo-EM PDB 7DVQ, chain x (PMID 33509932), resolves
DHX16 there. Borrow the order of PRP2-dependent catalytic priming before
branching from human major spliceosomes (doi:10.1038/s41586-023-06049-w).
Its transfer to the minor route is an assumption. Neither the structure
nor the packet measures the fraction that proceeds to exon ligation.

Reuse the active nuclear DHX16 inventory and its existing supply and loss.
As for major priming, assume rapid nuclear exchange with cytosolic ATP,
one effective ATP per productive transition and unit-pool priming on a
1 T scale. Omit phosphate and later remodeling costs. Count one generic
U12 intron per transcript, pooling both chemical steps and intervening
rearrangements in a 1 T mean delay within the competent complex. Each RNA
equivalent becomes one joined exon product and separately one intron
equivalent. The two counters do not represent equal nucleotide masses.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l04_minor_preb as minor, l04_priming as major, l10_exchange as energy
from runs.nuclear_inventory import cell, nucleus


class MinorActivation(Component):
    source = "CPX-26509 and PDB 7DVQ. Assume all successfully primed substrates can finish."
    activated: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    competent: Stock = reads_amount(U)
    joined: Stock = reads_amount(U)
    intron: Stock = reads_amount(U)
    remodeling = parameter(1 / (U * U * T), nonnegative=True)
    completion = parameter(1 / T, nonnegative=True)
    prime = cycle(
        rate=remodeling * enzyme * activated * atp,
        per_cycle=[spend(1, activated), spend(1, atp), form(1, adp), form(1, competent)],
        publish_extent=True,
    )
    excise = cycle(
        rate=completion * competent,
        per_cycle=[spend(1, competent), form(1, joined), form(1, intron)],
        publish_extent=True,
    )


competent = cell.stock(nucleus, "minor_primed_rna", U)
joined = cell.stock(nucleus, "minor_joined_rna", U)
intron = cell.stock(nucleus, "minor_intron_lariat", U)
activation = MinorActivation(
    activated=minor.activated, enzyme=major.dhx16, atp=energy.atp_c, adp=energy.adp_c,
    competent=competent, joined=joined, intron=intron,
)
parts: tuple[Component, ...] = (activation,)
# No prior products in the tracked background cohort.
start: dict[Stock, Quantity] = {competent: 0 * U, joined: 0 * U, intron: 0 * U}
