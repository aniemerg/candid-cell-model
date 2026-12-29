"""Q13237, P04792. PMID 19593530 reports direct Ser82 modification
by purified PKG II among several sites. Follow Ser82 alone as in
l12_mk5. Assume access of cytosolic HSPB1 to membrane-localized kinase.
No claim that this reaction dominates intestinal cells. PMC4565092
supports PKG II cyclic nucleotide recognition. For a dilute kinase
pulse approximate fast activation by occupancy of both sites per
catalytic subunit. Ignore depletion of the bulk cGMP signal.

At fixed MK5 vary PRKG2 and compare HSPB1 monomer capture during a
cyclase pulse. Use the existing hypothesis that marked protein no
longer sequesters ACTB. Each marked site costs one ATP, returns ADP
and remains in the total free, occupied and phosphorylated inventory.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l10_cyclase import cgmp
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l12_mk5 import site, marked
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ApicalMarking(Component):
    source = __doc__
    kinase: Stock = reads_amount(U)
    cyclic: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    # Equal independent 1 U binding scales, saturated turnover
    # matched to the MK5 illustration, protons implicit.
    half = parameter(1 * U, within=(0.001, 1000))
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    _fraction = cyclic / (half + cyclic)
    modify = cycle(rate=transfer * kinase * _fraction * _fraction * free * atp,
                   per_cycle=[move(1, free, marked), move(1, atp, adp)], publish_extent=True)


kinase = cell.stock(cytosol, "apical_prkg2_subunit_equivalents", U)
parts: tuple[Component, ...] = (
    ApicalMarking(kinase=kinase, cyclic=cgmp, free=site, marked=marked, atp=atp_c, adp=adp_c),
    synthesis(kinase, 0 * U / T, source="Optional membrane kinase supply."),
    degradation(kinase, 0.1 / T, source="Assume 10 T membrane lifetime as for MK5 activity."),
)
start: dict[Stock, Quantity] = {kinase: 0 * U}
