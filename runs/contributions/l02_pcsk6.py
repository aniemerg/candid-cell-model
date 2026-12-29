"""P29122. Does delayed PCSK6 arrival limit ANP release?

PMC4710517 places PCSK6 and corin on separate routes to activation
at the cell surface. Start at arrival, count one disulfide-linked
two-chain active corin per zymogen, and buffer water. Surface and
pericellular pools use cytosol as index only. Omit shedding.
Hepatocyte total PCSK6 turnover (PMID 29449567) does not identify
secreted enzyme residence in this cardiac setting.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_mmp13 import CollagenaseThree
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_hand2 import corin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CorinActivation(CollagenaseThree):
    source = "Assume unit encounter and 1 T cleavage as for surface proANP."


enzyme = cell.stock(cytosol, "pericellular_active_pcsk6", U)
precursor = cell.stock(cytosol, "surface_corin_zymogen", U)
held = cell.stock(cytosol, "surface_pcsk6_procorin", U)
parts: tuple[Component, ...] = (
    CorinActivation(free=enzyme, substrate=precursor, held=held, product=corin, finish=1 / T),
    *(part for pool, name in ((enzyme, "pcsk6"), (precursor, "procorin")) for part in (
        Access(pool=pool).named(name + "_access"),
        synthesis(pool, 0 * U / T, source="Independent conditional delivery."),
        degradation(pool, 0.1 / T, source="Borrow active corin lifetime for free pools."),
    )),
)
# At fixed proANP and zymogen compare NT-proANP and NPR1 occupancy
# across PCSK6 pulses. Include held in both protein totals, active
# corin only in the latter, with direct active input switched off.
start: dict[Stock, Quantity] = {s: 0 * U for s in (enzyme, precursor, held)}
