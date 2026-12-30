"""Q9H089, RHEA:19669, PMID 16209721. Human NMD3-bound pre-60S
structures (PMID 32669547) and yeast Nmd3-dependent Lsg1 activation
(PMC5376978) motivate the substrate choice and release step. Borrow
the coupling from yeast and assume other late maturation is permissive.

Pulse a distinct cytosolic NMD3-bound cohort, excluding the already
mature products of the RPL31 and GTPBP4 paths. Each completed particle
joins the same unpaired 60S pool used by l05_processome.supply.reserve.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import delivery_sources
from runs.contributions.l05_processome import spare
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LargeSubunitRelease(Component):
    source = (
        "Borrow GTPBP4 recruitment 4/(U T) and release 1/(U T). "
        "Assume one GTP hydrolysis per productive event. Water and "
        "proton buffered. Ignore abortive binding and NMD3 reimport."
    )
    enzyme: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    adapter: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    recruitment = parameter(4 / (U * T), nonnegative=True)
    hydrolysis = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=recruitment * enzyme * particle,
                 per_cycle=[move(1, particle, engaged), spend(1, enzyme)])
    finish = cycle(rate=hydrolysis * engaged * gtp,
                   per_cycle=[move(1, engaged, mature), form(1, adapter), form(1, enzyme),
                              move(1, gtp, gdp), form(1, pi)], publish_extent=True)


enzyme = cell.stock(cytosol, "available_lsg1", U)
particle = cell.stock(cytosol, "nmd3_pre60s", U)
engaged = cell.stock(cytosol, "lsg1_nmd3_pre60s", U)
adapter = cell.stock(cytosol, "released_nmd3", U)
route = LargeSubunitRelease(enzyme=enzyme, particle=particle, engaged=engaged, mature=spare,
                            adapter=adapter, gtp=gtp, gdp=gdp, pi=phosphate_c)
parts: tuple[Component, ...] = (
    route, Access(pool=enzyme).named("free_lsg1_access"),
    synthesis(enzyme, 0.025 * U / T, source="Borrow GTPBP4 steady supply at 0.25 U."),
    degradation(enzyme, 0.1 / T, source="Assume 10 T free lifetime as for GTPBP4."),
)
# NMD3 balance includes particle, engaged and released adapter.
start: dict[Stock, Quantity] = {enzyme: 0.25 * U, particle: 0 * U, engaged: 0 * U, adapter: 0 * U}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_lsg1 = measured_lifetime("LSG1", enzyme)
parts = life_lsg1.renew(parts)
start.update(life_lsg1.start)


# Human LSG1 (UniProtKB Q9H089, GO:0005829 cytosol, IDA) supplies LargeSubunitRelease.
# Human LSG1 is a cytoplasmic GTPase in late large ribosomal subunit maturation. Consider free
# LSG1 before engagement with an NMD3-containing pre-60S particle. PMID 16209721 and 32669547.
# One free GTPase can bind the late ribosomal particle. Engagement and GTP hydrolysis stay
# downstream. Assume immediate cytosolic availability on completion.
# Supply the lifetime owner's arrival pool. Its renewal still chooses any early loss and
# stabilization.
# Human Protein Atlas hepatocytes, ENSG00000041802, 22.9 nCPM. The optional HEPATOCYTE setting
# uses this relative RNA input.
# Assume a mean translation time of 658/400 T from the UniProt chain length. Select LSG1 in
# expression_sources.DETAILED to resolve a positive supply at its original nominal drive. A
# zero source retains an empty message cohort by default.
expression_birth = delivery_sources.replace_supply(
    parts, "LSG1", life_lsg1.arrival, location="cytosol", route="direct",
    resident=True, residues=658, ncpm=22.9, precursor=False,
)
parts = expression_birth.parts
start.update(expression_birth.start)
