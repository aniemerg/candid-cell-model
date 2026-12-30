"""For an initial nuclear pSer253 pulse, reassign some available FOXO3
to marked. Increasing SCP4 competes with YWHAZ for this cohort and
returns available FOXO3 to the CAT expression branch. Count marked,
available and exported FOXO3 once each. Subsequent background cycles
retain l04_foxo3's implicit marking and resetting.

Later change (l04_akt_foxo, untested): nuclear AKT1 now makes the
pSer253 form from available FOXO3, so the pulse has a source.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l04_foxo3 import foxo3, ywhaz, bound
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Foxo3Retention(Component):
    source = (
        "Q05D32 RHEA:20629. PMID 28851713 reports nuclear SCP4 action "
        "on FOXO3a Ser253 and retention in a hepatic context. Transfer "
        "the molecular effect to the illustrative FOXO3 shuttle only. "
        "Assume other export prerequisites met and equal dephosphorylation "
        "and export hazards at 1 U partners, using CPX-1147 shuttle scale. "
        "Water buffered, rapid phosphate exchange with cytosol."
    )
    enzyme: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    exported: Stock = reads_amount(U)
    hydrolysis = parameter(1 / (U * T), nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    rescue = cycle(rate=hydrolysis * enzyme * marked,
                   per_cycle=[move(1, marked, available), form(1, pi)], publish_extent=True)
    export = cycle(rate=capture * marked * carrier,
                   per_cycle=[spend(1, marked), spend(1, carrier), form(1, exported)],
                   publish_extent=True)


active = cell.stock(nucleus, "active_ctdspl2", U)
marked = cell.stock(nucleus, "foxo3_pser253", U)
route = Foxo3Retention(enzyme=active, marked=marked, available=foxo3, pi=phosphate_c,
                       carrier=ywhaz, exported=bound)
parts: tuple[Component, ...] = (
    route, Access(pool=marked).named("foxo3_ser253_access"),
    synthesis(active, 0.05 * U / T, source="Assume balanced delivery at 1 U."),
    degradation(active, 0.05 / T, source="Assume 20 T persistence beyond export pulse."),
)
start: dict[Stock, Quantity] = {active: 1 * U, marked: 0 * U}


# CTDSPL2 (UniProt Q05D32, RHEA:20629) supplies the nucleus pool read by Foxo3Retention.
# Combine folding and nuclear delivery into one effective transit. Count each completed
# chain once after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "CTDSPL2", active, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
