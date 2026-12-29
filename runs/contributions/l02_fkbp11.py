"""Q9NYL4. PMC11617091 reports human FKBP11 association with
translating Sec61 and impaired EpCAM biogenesis on FKBP11 depletion.
Represent a conditional epithelial message. Lump membrane insertion
and cleavage into LuminalTransit. Resolve the folding outcome at
completion without assigning a specific proline bond or requiring
FKBP11 for translocation. Glycosylation and disposal machinery buffered.

Assume independent folding and disposal hazards 0.25 and 1 per T,
plus 1/(U T) assisted maturation. One chain either enters shared COPII
traffic or is retired. Rates illustrative. Hepatocyte half-lives in
hours (PMID 29449567) lack a mapping to T in this epithelial context.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l06_secretory import LuminalTransit, site, free
from runs.contributions import l11_copii as coat
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class EpCAMTransit(LuminalTransit):
    source = __doc__


class EpCAMFolding(Component):
    source = __doc__
    enzyme: Stock = reads_amount(U)
    chain: Stock = reads_amount(U)
    folded: Stock = reads_amount(U)
    retired: Stock = reads_amount(U)
    assisted = parameter(1 / (U * T), nonnegative=True)
    basal = parameter(0.25 / T, nonnegative=True)
    disposal = parameter(1 / T, nonnegative=True)
    mature = flow(source=chain, target=folded, rate=(basal + assisted * enzyme) * chain,
                  publish_total=True)
    discard = flow(source=chain, target=retired, rate=disposal * chain, publish_total=True)


active = cell.stock(cytosol, "er_membrane_fkbp11", U)
states = tuple(cell.stock(cytosol, "epcam_" + stage, U) for stage in
               ("message", "translocating", "nascent", "folded", "retired", "coated", "outbound", "golgi"))
message, occupied, nascent, folded, retired, coated, outbound, golgi = states
parts: tuple[Component, ...] = (
    EpCAMTransit(template=message, channel=site, ribosome=free, complex_=occupied, lumen=nascent),
    EpCAMFolding(enzyme=active, chain=nascent, folded=folded, retired=retired),
    coat.Budding(cargo=folded, capacity=coat.free, loaded=coated, outbound=outbound,
                 arrived=golgi).named("epcam_export"),
    synthesis(active, 0.1 * U / T, source="Assume effective insertion supporting 1 U."),
    degradation(active, 0.1 / T, source="Assume 10 T mean lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U, **{s: 0 * U for s in states}}
