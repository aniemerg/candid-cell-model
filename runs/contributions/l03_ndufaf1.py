"""Q9Y375 NDUFAF1 completes the MCIA core that holds new ND2.

Complex Portal CPX-6322 (human table line 814, ECO:0005547): TMEM126B,
TMEM186, ECSIT, COA1, ACAD9 and NDUFAF1, all copy numbers unresolved.
PMID 32320651 human knockout cells, R-HSA-5689052. ACAD9 binds both
NDUFAF1 and ECSIT, and loss of one lowers the others (Nouws et al.,
Cell Metab 2010, human cells). The cell already forms ACAD9:ECSIT
sites (l03_oleate) and lets them shield new ND2 with COA1 support
(l03_mtnd2), assuming every other MCIA partner sufficient.

Here an ACAD9:ECSIT site must take one NDUFAF1 before it can hold
ND2. The cargo transfer is ND2 into the membrane arm module. With
NDUFAF1 scarce, fewer sites are competent, more free ND2 is left to
YME1L1, and fewer module sets reach complex I. NDUFAF1 stays on the
site while ND2 is held, returns with the site at module commitment,
can then leave, and is lost only while free. TMEM126B and TMEM186
stay absorbed in the site.

Measured context, primary human hepatocytes, not mapped to U. Niu et
al. PMID 35579278 EV2 Tab3: NDUFAF1 1.23e5 copies per cell (row
10289), COA1 5.09e4 (row 8875). ECSIT, ACAD9, TMEM126B and TMEM186
have no estimate there, which is unknown and not zero. Mathieson et
al. PMID 29449567 Data 2 row 6023: NDUFAF1 half-lives 41.501 and
39.862 h, gene level, used below at the l03_oleate clock of 10 min/T.
Row 44 gives ACAD9 86.818 and 83.937 h, already used in l03_oleate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_oleate import bound
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class McIaCore(Component):
    source = (
        "Assumed. One NDUFAF1 per ACAD9:ECSIT site, 1 T capture at "
        "unit partners and a mean 10 T before an idle core parts. "
        "A core holding ND2 does not part."
    )
    site: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    parting = parameter(0.1 / T, nonnegative=True)
    join = cycle(rate=binding * site * factor,
                 per_cycle=[spend(1, site), spend(1, factor), form(1, core)], publish_extent=True)
    separate = cycle(rate=parting * core,
                     per_cycle=[spend(1, core), form(1, site), form(1, factor)])


ndufaf1 = cell.stock(matrix, "free_ndufaf1", U)
core = cell.stock(matrix, "acad9_ecsit_ndufaf1_core", U)
loss = 0.693147 / (40.6815 * 6 * T)
parts: tuple[Component, ...] = (
    McIaCore(site=bound, factor=ndufaf1, core=core).named("l03_ndufaf1_mcia_core"),
    Access(pool=ndufaf1).named("l03_free_ndufaf1_access"),
    Access(pool=core).named("l03_mcia_core_access"),
    synthesis(ndufaf1, loss * (1 * U), source="Balance unit free NDUFAF1. No Translation makes it."),
    degradation(ndufaf1, loss, source="Hepatocyte NDUFAF1 half-life proxy above."),
)
# Illustrative. With the optional ECSIT cohort present, lower NDUFAF1
# and compare shielded ND2, ND2 lost to YME1L1 and module sets. Total
# NDUFAF1 is free plus cores plus cores holding ND2 in l03_mtnd2.
start: dict[Stock, Quantity] = {ndufaf1: 1 * U, core: 0 * U}
