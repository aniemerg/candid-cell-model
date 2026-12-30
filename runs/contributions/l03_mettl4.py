"""Q8N3J2 RHEA:62672. U2 already has ribose methylation at A30.

PMID 31913360 reports 0.43 micromolar apparent U2 Km in vitro.
PMC7264358 links internal m6Am to splicing. Model a sensitivity case
for the delay before an additional cohort becomes recruitment-ready.
Allow both forms to enter U2AF recruitment. Merge their identities
after assembly because the shared ACTB and ALDH2 reporters have no
established site-specific effect. Other particle components in excess.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l04_u2af import free_u2
from runs.contributions.l07_kmt2a import sam, sah
from runs.nuclear_inventory import cell, nucleus
from runs import expression_sources
from runs.protein_turnover import degradation


class U2Maturation(Component):
    source = (
        "Assume 1 U half-saturation for U2 and SAM without converting "
        "assay concentrations. Borrow U2AF 1/T scale for turnover and "
        "marked readiness. Use a twofold slower Am30 exit as a hypothesis "
        "with equal rates as a neutral case. Cap both exits at 2/T."
    )
    enzyme: Stock = reads_amount(U)
    am: Stock = reads_amount(U)
    m6am: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    early = parameter(0.5 / T, nonnegative=True)
    late = parameter(1 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(am, capacity=limit * am, grant=proportional)
    methylate = cycle(
        rate=turnover * enzyme * am / (1 * U + am) * donor / (1 * U + donor),
        per_cycle=[spend(1, am), spend(1, donor), form(1, m6am), form(1, product)],
        publish_extent=True,
    )
    bypass = flow(source=am, target=ready, rate=early * am, publish_total=True)
    mature = flow(source=m6am, target=ready, rate=late * m6am, publish_total=True)


active = cell.stock(nucleus, "active_mettl4", U)
am = cell.stock(nucleus, "u2_am30", U)
m6am = cell.stock(nucleus, "u2_m6am30", U)
route = U2Maturation(enzyme=active, am=am, m6am=m6am, donor=sam, product=sah, ready=free_u2)
# METTL4 (UniProt Q8N3J2, RHEA:62672) supplies the nucleus pool read by U2Maturation.
# Combine folding and nuclear delivery into one effective transit. Assume one available site
# per mature chain, with any partners permissive.
# Select this gene in expression_sources.DETAILED for finite mRNA and shared ribosomes.
expression_birth = expression_sources.supply(
    "METTL4", active, 0.05 * U / T,
    source='Assume nuclear delivery balancing 1 U enzyme.',
    route="nuclear", existing_message=True,
)
parts: tuple[Component, ...] = (
    route,
    *expression_birth.parts,
    degradation(active, 0.05 / T, source="Assume 20 T lifetime slow relative to recruitment."),
)
start: dict[Stock, Quantity] = {active: 1 * U, am: 0 * U, m6am: 0 * U}
start.update(expression_birth.start)
