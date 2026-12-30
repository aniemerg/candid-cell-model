"""Optional ciliated-cell CCP2. PMID 25103237 reports mammalian
CCP2 deglutamylation and delta-2 tubulin formation. Assume human
Q5U5Z8 can also access released dimers prior to TTL capture. No
tyrosine cleavage by CCP2 here. Return delta-2 dimers to the shared
assembly supply without routing them through TTL. Compare TTL ligation
and IFT74 delivery at fixed incoming dimer pulse. One free Glu per cut,
one dimer per subsequent release, no nucleotide charge for hydrolysis.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share
from runs.contributions.l05_ttl import incoming
from runs.contributions.l06_ift74 import soluble
from runs.contributions.l08_ttll7 import glutamate
from runs.contributions.l12_ccp1 import soluble as delta2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation


class SolubleTailCleavage(Component):
    source = __doc__
    enzyme: Stock = reads_amount(U)
    detyr: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    glu: Stock = reads_amount(U)
    mixed: Stock = reads_amount(U)
    # Assume active zinc enzyme and buffered water. Match TTL capture
    # at 1 U and use TTL bypass rate for losing tail identity. Allow
    # twice the combined nominal TTL capture and escape rate for access.
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(detyr, capacity=ceiling * detyr, grant=proportional)
    activity = parameter(0.5 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    trim = cycle(rate=activity * enzyme * detyr,
                 per_cycle=[move(1, detyr, product), form(1, glu)], publish_extent=True)
    deliver = flow(source=product, target=mixed, rate=release * product, publish_total=True)


active = cell.stock(cytosol, "active_agbl2", U)
# Newly supplied AGBL2 must acquire Zn(2+) before catalysis.
# The initial competent amount already includes its ligand. bl_cof_agbl2
# releases it on retirement using this same hazard for occupied sites.
from runs.expression_inventory import cytosol as agbl2_location
from runs.nuclear_inventory import cell as agbl2_inventory
from runs.contributions.l09_turnover import Access as agbl2_access
agbl2_unloaded = agbl2_inventory.stock(agbl2_location, "agbl2_unloaded", U)
agbl2_retirement = 0.05 / T

# AGBL2 (UniProt Q5U5Z8, RHEA:60004) supplies the cytosol pool read by SolubleTailCleavage.
# Delay cytosolic competence by one effective folding step. Assume one available site per
# mature chain, with any partners permissive.
# The empty message cohort replaces the optional zero supply. The initial protein is
# unchanged.
expression_birth = expression_sources.supply(
    "AGBL2", agbl2_unloaded, 0 * U / T,
    source='Optional pulse in ciliated cells.',
    route="folding", existing_message=True,
)
parts: tuple[Component, ...] = (
    SolubleTailCleavage(enzyme=active, detyr=incoming, product=delta2, glu=glutamate, mixed=soluble),
    *expression_birth.parts,
    degradation(agbl2_unloaded, agbl2_retirement, source="Borrow CCP1 illustrative 20 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
start.update(expression_birth.start)
start[agbl2_unloaded] = 0 * U
parts = (*parts,
    agbl2_access(pool=agbl2_unloaded).named("bl_agbl2_unloaded_access"),
    agbl2_access(pool=active).named("bl_agbl2_competent_access"),
)
