"""R-HSA-8867288. PMID 18264092 links OS9 clients to SEL1L-HRD1,
PMID 19084021 supports OS9-dependent ubiquitination. Select HRD1
among the alternatives. Use the shared ER boundary handles for
luminal OS9 and cytosolic Ub transfer, assuming partial exposure.
Compare ordinary lectin delivery with this retained complex route
at fixed trimmed substrate and a finite charged UBE2G2 pulse.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l02_os9 import os9, on_os9
from runs.contributions.l09_ube2g2 import active, aup1, charged, idle, stages
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class LectinPriming(Component):
    source = (
        "Assume a DERL2 site and HRD1-SEL1L unit per OS9 client. "
        "Borrow 1 T recruitment and 2 T escape from AUP1 at unit "
        "inputs. Lump AUP1 recruitment and first transfer at 1/T "
        "at unit inputs. OS9 and DERL2 released at priming. Only "
        "three further Ub needed before the existing extraction."
    )
    client: Stock = reads_amount(U)
    lectin: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    channel: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    empty: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    binding = parameter(1 / (U * U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    bind = cycle(rate=binding * client * ligase * channel,
                 per_cycle=[spend(1, client), spend(1, ligase), spend(1, channel), form(1, held)])
    release = cycle(rate=escape * held,
                    per_cycle=[spend(1, held), form(1, client), form(1, ligase), form(1, channel)])
    prime = cycle(rate=transfer * held * adaptor * donor,
                  per_cycle=[spend(1, held), spend(1, adaptor), spend(1, donor),
                             form(1, empty), form(1, tagged), form(1, channel), form(1, lectin)],
                  publish_extent=True)


derl2 = cell.stock(cytosol, "er_derl2_sites", U)
held = cell.stock(cytosol, "er_derl2_os9_hrd1_sel1l_client", U)
parts: tuple[Component, ...] = (
    LectinPriming(client=on_os9, lectin=os9, ligase=active, channel=derl2, held=held,
                  adaptor=aup1, donor=charged, empty=idle, tagged=stages[1]),
    Access(pool=on_os9).named("os9_client_access"),
    Access(pool=active).named("hrd1_sel1l_access"),
    Access(pool=held).named("derl2_complex_access"),
    Access(pool=derl2).named("derl2_site_access"),
    synthesis(derl2, 0 * U / T, source="Optional site pulse, active fraction unknown."),
    degradation(derl2, 0.1 / T, source="Borrow AUP1 free lifetime."),
)
# Add held to OS9, DERL2, HRD1 and client totals until escape or transfer.
start: dict[Stock, Quantity] = {derl2: 0 * U, held: 0 * U}
