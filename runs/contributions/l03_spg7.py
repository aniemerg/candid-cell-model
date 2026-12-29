"""Q9UQ90 RHEA:13065, PMC2754935. Treat human SPG7 with AFG3L2
as an additional mature mixed m-AAA hexamer cohort, distinct from
AFG3L2 homohexamers. Extrapolate mammalian MrpL32 processing
(Nolden et al., Cell 2005) to these sites. Mixed particles are now
assembled from free SPG7 and the free AFG3L2 subunits of l03_afg3l2,
assuming three of each. The ratio is not established for human cells.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l03_afg3l2 as homo
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MixedProcessing(Component):
    source = (
        "Match homohexamer unit-input 1/T cleavage, 1 U ATP midpoint "
        "and one minimum ATP cost per processed L32. Buffer water and "
        "protons. Both proteases supply the same LSU incorporation step."
    )
    enzyme: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    leader: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    process = cycle(
        rate=cleavage * enzyme * precursor * atp / (1 * U + atp),
        per_cycle=[spend(1, precursor), spend(1, atp), form(1, product), form(1, leader),
                   form(1, adp), form(1, pi)], publish_extent=True,
    )


class MixedAssembly(Component):
    source = (
        "Assumed. Three AFG3L2 and three SPG7 per particle in one "
        "lumped step at 1/(U T), as for the homohexamer. SPG7 does not "
        "assemble without AFG3L2 (Koppen et al., Mol Cell Biol 2007)."
    )
    partner: Stock = reads_amount(U)
    subunit: Stock = reads_amount(U)
    hexamer: Stock = reads_amount(U)
    joining = parameter(1 / (U * T), nonnegative=True)
    build = cycle(rate=joining * partner * subunit,
                  per_cycle=[spend(3, partner), spend(3, subunit), form(1, hexamer)],
                  publish_extent=True)


active = cell.stock(matrix, "mixed_spg7_afg3l2_hexamer", U)
spg7 = cell.stock(matrix, "free_mature_spg7", U)
route = MixedProcessing(enzyme=active, precursor=homo.precursor, product=homo.mature,
                        leader=homo.leader, atp=homo.atp_m, adp=homo.adp_m, pi=homo.phosphate)
# Mathieson PMID 29449567 Data 2 row 4566. Use mean of 57.37 and
# 60.973 h nondividing hepatocyte SPG7 half-lives as a proxy for
# mixed particle loss, borrowing l03_afg3l2 local 10 min/T mapping.
loss = 0.693147 / (59.1715 * 6 * T)
# Rest point. 0.5 U particles lose 9.762e-4 U/T. With free AFG3L2
# at 0.0273 U free SPG7 rests at 0.0357 U. Supply is three per
# particle plus the free loss: 2.9285e-3 + 1.7871e-3 = 4.7156e-3 U/T.
# Replaces a direct particle supply. No Translation makes SPG7.
parts: tuple[Component, ...] = (
    route, Access(pool=homo.precursor).named("pre_mrpl32_access"),
    MixedAssembly(partner=homo.subunit, subunit=spg7, hexamer=active).named("l03_spg7_mixed_assembly"),
    Access(pool=spg7).named("free_mature_spg7_access"),
    synthesis(spg7, 0.0047156 * U / T, source="Balance 0.5 U mixed particles."),
    degradation(spg7, 0.05 / T, source="Assumed 20 T mean life of an unassembled subunit."),
    degradation(active, loss, source="Hepatocyte SPG7 proxy above."),
)
# Hold pre-L32 fixed. Sum both processing extents for released leaders.
# Raise SPG7 supply and compare homohexamers and MRPL32 maturation.
start: dict[Stock, Quantity] = {active: 0.5 * U, spg7: 0.0357 * U}
