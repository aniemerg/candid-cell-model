"""Q9BZQ4, RHEA:21360. Human recombinant NMNAT2 forward
photometric assay (PMID 16118205 Table 1): apparent Km 32 µM NMN,
204 µM ATP. The 70 µM NAD value belongs to reverse HPLC cleavage.
Use synthesis only under a low-PPi assumption, buffered Mg and H+.
Represent cytosol-facing Golgi enzyme with access to released NMN
and LDH's NAD pool. l01_nmnat3 owns shared NMN allocation.

Assume fixed volume with 1 U equivalent to 100 µM for this rate
law only. Independent saturation is approximate. Use synthetic 1/T
turnover per active unit as in NMNAT3, not mass-specific Vmax.
A small sustained 0.1 U cohort leaves NMN for nuclear transfer."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from runs.contributions.l06_nudt12 import released
from runs.contributions.l06_ldh4 import nad
from runs.contributions.l10_exchange import atp_c
from runs.contributions.l05_dtd1 import ppi
from runs.contributions.l09_turnover import Access


class GolgiNADSupply(Component):
    source = __doc__
    active: Stock = reads_amount(U)
    nmn: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    nad: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    salvage = cycle(
        rate=turnover * active * nmn / (0.32 * U + nmn) * atp / (2.04 * U + atp),
        per_cycle=[spend(1, nmn), spend(1, atp), form(1, nad), form(1, ppi)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "golgi_active_nmnat2", U)
# R-HSA-197266 names the catalytic metal. l11b_nmnat2_magnesium loads one Mg2+
# per enzyme from the cytosolic pool of l07_slc41a1 and releases it again,
# citing the isozyme metal preferences of PMID 17402747; only the loaded form
# catalyses, so the metal is no longer buffered here. The state is declared
# with the enzyme, as its owner, to keep the two files from importing each
# other. PMID 17402747 also reports an ordered mechanism with ATP binding
# before NMN, so the product of two Michaelis terms above approximates a
# compulsory-order mechanism rather than independent binding.
loaded = cell.stock(cytosol, "golgi_nmnat2_magnesium", U)
reaction = GolgiNADSupply(
    active=loaded,
    nmn=released,
    atp=atp_c,
    nad=nad,
    ppi=ppi,
)
# Active NMNAT2 is drawn by its first-order loss and by the MYCBP2-FBXO45-SKP1
# ligase in l09_fbxo45_nmnat2. One policy, here.
parts: tuple[Component, ...] = (reaction, Access(pool=active).named("l09b_golgi_nmnat2_access"), *(
    process for enzyme in (active,) for process in (
        synthesis(enzyme, 0.01 * U / T, source="Assume balanced supply at 0.1 U active enzyme."),
        degradation(enzyme, 0.1 / T, source="Assume slow loss with 10 T mean lifetime."),
    )
))
start: dict[Stock, Quantity] = {
    active: 0.1 * U,
    loaded: 0 * U,
}
