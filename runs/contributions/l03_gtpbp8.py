"""Q8N3Z3, PMID 38969660 human large-subunit intermediates and RNA
association. PMID 37971521 reports isolated intrinsic GTPase kinetics
Km 0.20 ± 0.04 mM, kcat 0.0079 ± 0.0033 per minute. Assume a
hydrolysis-linked release for an additional late intermediate pulse.
This does not assign a stoichiometry to all 39S maturation pathways.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l03_mto1 import gdp
from runs.contributions.l06_mterf4 import mature_large
from runs.contributions.l10_respiration import phosphate
from runs.contributions.l12_mocs1 import gtp
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation


class LateLSU(Component):
    source = (
        "Assume one matrix-side factor per late particle, one turnover "
        "per release and buffered water. Choose 0.2 mM GTP/U and 10 "
        "min/T locally for the intrinsic reference, yielding 1 U half "
        "response and 0.079/T. Unknown particle stimulation is omitted. "
        "Assume 1 T encounter at unit inputs and bound factor protection."
    )
    factor: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    fuel: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter(0.079 / T, nonnegative=True)
    half = parameter(1 * U, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(factor, capacity=limit * factor, grant=proportional)
    bind = cycle(rate=association * client * factor,
                 per_cycle=[spend(1, client), spend(1, factor), form(1, held)])
    release = cycle(
        rate=turnover * held * fuel / (half + fuel),
        per_cycle=[spend(1, held), spend(1, fuel), form(1, factor),
                   form(1, ready), form(1, spent), form(1, pi)],
        publish_extent=True,
    )


factor = cell.stock(matrix, "active_gtpbp8", U)
client = cell.stock(matrix, "late_39s_before_gtpbp8", U)
held = cell.stock(matrix, "gtpbp8_bound_39s", U)
route = LateLSU(factor=factor, client=client, held=held, ready=mature_large,
                fuel=gtp, spent=gdp, pi=phosphate)
# Newly supplied GTPBP8 must acquire Mg(2+) before catalysis.
# The initial competent amount already includes its ligand. bl_cof_gtpbp8
# releases it on retirement using this same hazard for occupied sites.
from runs.expression_inventory import matrix as gtpbp8_location
from runs.nuclear_inventory import cell as gtpbp8_inventory
from runs.contributions.l09_turnover import Access as gtpbp8_access
gtpbp8_unloaded = gtpbp8_inventory.stock(gtpbp8_location, "gtpbp8_unloaded", U)
gtpbp8_retirement = 0.05 / T

# GTPBP8 (UniProt Q8N3Z3, RHEA:19669) supplies the matrix pool read by LateLSU.
# Combine matrix entry and maturation into one effective transit. Assume one available site
# per mature chain, with any partners permissive.
# Select this gene in expression_sources.DETAILED for finite mRNA and shared ribosomes.
expression_birth = expression_sources.supply(
    "GTPBP8", gtpbp8_unloaded, 0.05 * U / T,
    source='Assume balanced free factor delivery.',
    route="matrix", existing_message=True,
)
parts: tuple[Component, ...] = (
    route,
    *expression_birth.parts,
    degradation(gtpbp8_unloaded, gtpbp8_retirement, source="Borrow TRMT61B mean life 20 T."),
)
# Vary GTP with a fixed late cohort and ND6 template. Each release
# supplies one reusable 39S and one GDP. Client + held + cumulative
# release tracks the pulse independently of other 39S sources.
start: dict[Stock, Quantity] = {factor: 1 * U, client: 0 * U, held: 0 * U}
start.update(expression_birth.start)
start[gtpbp8_unloaded] = 0 * U
parts = (*parts,
    gtpbp8_access(pool=gtpbp8_unloaded).named("bl_gtpbp8_unloaded_access"),
)
