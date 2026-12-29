"""Intestinal L-cell pulse, separate from alpha-cell PC2 processing.
Track one GLP-1 region per chain through amidation and extracellular
DPP4 or recipient GLP1R capture. Each PAL event releases glyoxylate.
Compare delayed receptor occupancy with reduced granule ascorbate
limiting versus abundant. Stop other proglucagon regions at cleavage.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_gcg import GranuleConversion, coat
from runs.contributions.l02_trh import pc1
from runs.contributions.l05_glp1r import peptide
from runs.contributions.l06_cyb561 import reduced, acceptor
from runs.contributions.l09_pam import GranuleAmidation, active, glyoxylate
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_maoa import oxygen
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class IntestinalConversion(GranuleConversion):
    source = (
        "R-HSA-381798 doi:10.1152/physrev.00008.2021. PC1/3 route "
        "to GLP-1(7-37). Assume rapid trimming and PC1 delivery to "
        "granules, borrowing GCG 0.5/T packaging, 1/T net processing "
        "and 1 U midpoint. Count residual fragments as a set per chain."
    )


class GlycineHydroxylation(Component):
    source = (
        "P19021 PAM. Assume shared PAL-active PAM retains competent "
        "copper-loaded PHM. Count two one-electron ascorbate oxidations "
        "per oxygen with rapid O2 equilibration, buffered water and H+. "
        "Assume first transfer limits, unit input rate 1 U/T. Select "
        "the amidated branch only and borrow ADM granule exit."
    )
    enzyme: Stock = reads_amount(U)
    gly: Stock = reads_amount(U)
    hydroxyl: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    radical: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * U * T), nonnegative=True)
    convert = cycle(rate=activity * enzyme * gly * gas * donor,
                    per_cycle=[move(1, gly, hydroxyl), spend(1, gas), move(2, donor, radical)],
                    publish_extent=True)


er, packed, outbound, golgi, granule, gly, residual, hydroxyl, mature = states = tuple(
    cell.stock(cytosol, "lcell_" + name, U) for name in (
        "progcg_er", "progcg_copii", "progcg_outbound", "progcg_golgi", "progcg_granule",
        "glp1_7_37", "progcg_fragments", "glp1_hydroxyglycine", "glp1_7_36_amide",
    )
)
parts: tuple[Component, ...] = (
    coat.Budding(cargo=er, capacity=coat.free, loaded=packed, outbound=outbound,
                 arrived=golgi).named("lcell_progcg_export"),
    IntestinalConversion(golgi=golgi, intermediate=granule, enzyme=pc1, hormone=gly, coproduct=residual),
    Access(pool=reduced).named("granule_ascorbate_access"),
    GlycineHydroxylation(enzyme=active, gly=gly, hydroxyl=hydroxyl, gas=oxygen,
                         donor=reduced, radical=acceptor),
    GranuleAmidation(enzyme=active, intermediate=hydroxyl, amide=mature,
                     acid=glyoxylate, bath=peptide).named("lcell_glp1_amidation"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
