"""CP-6133. The SAM site is built from SAMM50 and the two metaxins.

Complex Portal CPX-6133 (human table line 686, ECO:0000353, PMID
31387448 and R-HSA-1252247) lists the sorting and assembly machinery as
MTX2 O75431, MTX1 Q13505 and SAMM50 Q9Y512, with copy numbers
unresolved. The record was read from the queue; the paper was not.

l03_samm50 carries that machinery as one effective insertion capacity
and says so, with a single balanced supply of "available
SAMM50:metaxin sites" and no subunit of its own, so no component could
be limiting. The same capacity is read by l03_mib, where SAMM50 holds
the MICOS bridge at crista contacts, and by l03_samm50_vdac.

Here free SAMM50, MTX1 and MTX2 assemble one site each, one copy of
each per site since the record leaves the numbers open, and the site
comes apart slowly. So the answer the record asks for becomes a
property of the cell: whichever of the three is scarcest limits the
site, and the sites that insert TOMM40 and VDAC are the same sites that
the MIB complex holds at crista contacts.

Another component sees barrel insertion, and with it the TOM pore pool
that every presequence precursor uses, depend on three proteins rather
than on one effective capacity. A site held by MICOS is a site not
inserting barrels, which l03_mib already represents; now a shortage of
either metaxin does the same.

The background supply of whole sites in l03_samm50 is kept, as for the
other explicit cohorts in this cell, so the default cell is unchanged
and the three free cohorts start empty. Copy numbers above one per site,
the order of assembly and the membrane topology are not resolved.
Sites and subunits are conserved across free and assembled forms.
Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_samm50 import active
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SortingMachineryAssembly(Component):
    source = (
        "CPX-6133 for the membership; the record leaves copy numbers "
        "unresolved and gives no rate. Assumed: one of each subunit per "
        "site, assembly at 1/(U U T) and a mean 20 T before an idle site "
        "parts, the scales used for the other outer-membrane assemblies "
        "here. Parting returns all three subunits. Sites engaged with a "
        "client or with MICOS are not followed here, as l03_samm50 and "
        "l03_mib keep their own states."
    )
    samm50: Stock = reads_amount(U)
    mtx1: Stock = reads_amount(U)
    mtx2: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    binding = parameter(1 / (U * U * T), nonnegative=True)
    parting = parameter(0.05 / T, nonnegative=True)
    build = cycle(rate=binding * samm50 * mtx1 * mtx2,
                  per_cycle=[spend(1, samm50), spend(1, mtx1), spend(1, mtx2), form(1, site)],
                  publish_extent=True)
    separate = cycle(rate=parting * site,
                     per_cycle=[spend(1, site), form(1, samm50), form(1, mtx1), form(1, mtx2)],
                     publish_extent=True)


samm50, mtx1, mtx2 = (
    cell.stock(cytosol, name, U) for name in ("free_samm50", "free_mtx1", "free_mtx2")
)
# Measured, non-dividing primary human hepatocytes (Mathieson et al.,
# PMID 29449567): MTX1 144.441 and 98.009 h (row 2840), SAMM50 338.143
# and 231.741 h (row 4200), both gene-level totals. Means on the 10 min
# per T clock this family uses, applied to the free forms as proxies.
# MTX2 has no row there, so it borrows the MTX1 rate: unknown, not zero.
mtx1_loss = 0.693147 / (121.225 * 6 * T)
samm50_loss = 0.693147 / (284.942 * 6 * T)
parts: tuple[Component, ...] = (
    SortingMachineryAssembly(samm50=samm50, mtx1=mtx1, mtx2=mtx2,
                             site=active).named("l03b_sam_site_assembly"),
    *(Access(pool=s).named("l03b_free_" + n + "_access") for s, n in (
        (samm50, "samm50"), (mtx1, "mtx1"), (mtx2, "mtx2"),
    )),
    synthesis(samm50, 0 * U / T, source="Optional free SAMM50 cohort. The whole-site supply stays in l03_samm50."),
    degradation(samm50, samm50_loss, source="Hepatocyte SAMM50 half-life proxy above."),
    synthesis(mtx1, 0 * U / T, source="Optional free MTX1 cohort."),
    degradation(mtx1, mtx1_loss, source="Hepatocyte MTX1 half-life proxy above."),
    synthesis(mtx2, 0 * U / T, source="Optional free MTX2 cohort."),
    degradation(mtx2, mtx1_loss, source="MTX1 proxy, borrowed for MTX2."),
)
# The assembled site keeps its declaration, start, supply, loss and
# policy with its owner in l03_samm50. Illustrative: supply two of the
# three subunits and vary the third, then compare inserted TOMM40, free
# TOM entry sites and the MICOS contacts of l03_mib.
start: dict[Stock, Quantity] = {samm50: 0 * U, mtx1: 0 * U, mtx2: 0 * U}
