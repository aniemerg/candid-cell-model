"""Let BAP1 exchange with ASXL1 and release reusable ubiquitin.

CPX-414, PMID 20436459 and PMC10411902 support the core and its action
on H2AK119ub. PMID 26416890 motivates competition between ASXL partners.
The 1:1 functional units, free-core exchange and residence are assumptions.
Keep the original supply and loss of assembled enzyme in l07_mbd6. Release
can divert its BAP1 to ASXL2 or ASXL3. MBD6-associated and HCF1-engaged
cores have to be released before this exchange can take place.

In the donor-limited cell replace the original hydrolysis and its MBD6
control together. The coefficient matches the reference 0.2/T per U
enzyme in the dilute limit. The common half-response and effect of MBD6
on access are hypothetical. Hydrolysis with buffered water releases a
ubiquitin to the same pool used in E2 charging. Other ubiquitin sources
and sinks remain open elsewhere in this cell.
"""

from cellmodel import Component, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_bap1_core import bap1
from runs.contributions.l07_mbd6 import prdub, associated, access
from runs.contributions.l09_ube2e1 import ubiquitin
from runs.nuclear_inventory import cell, nucleus, h2a, h2aub


class CoreExchange(Component):
    source = __doc__
    enzyme: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    association = parameter(0.5 / (U * T), nonnegative=True)
    release = parameter(0.1 / T, nonnegative=True)
    assemble = cycle(
        rate=association * enzyme * partner,
        per_cycle=[spend(1, enzyme), spend(1, partner), form(1, core)],
        publish_extent=True,
    )
    free = cycle(
        rate=release * core,
        per_cycle=[spend(1, core), form(1, enzyme), form(1, partner)],
        publish_extent=True,
    )


class RecycleMark(Component):
    source = __doc__
    core: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    free_site: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    activity = parameter(0.2 / (U * T), nonnegative=True)
    enrichment = parameter(1.5, nonnegative=True)
    half = parameter(2 * U, within=(0.001, 1000))
    hydrolyze = cycle(
        rate=activity * (core + enrichment * local) * marked * half / (half + marked),
        per_cycle=[move(1, marked, free_site), form(1, released)],
        publish_extent=True,
    )


asxl1 = cell.stock(nucleus, "free_asxl1", U)
start = {asxl1: 0 * U}
exchange = CoreExchange(enzyme=bap1, partner=asxl1, core=prdub).named("assemble_414")
explicit = RecycleMark(
    core=prdub, local=associated, marked=h2aub, free_site=h2a, released=ubiquitin,
).named("recycle_414")
parts = (exchange,)
