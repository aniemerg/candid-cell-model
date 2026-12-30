"""Q92565. PMID 10486569 exchange activity. PMID 29290587,
Xenopus and mammalian cell work, supports a RAPGEF5-dependent
increment in nuclear beta-catenin. Select nuclear Rap1A from
the proposed Rap1A/B mechanism. No direct cargo complex inferred.
Treat l06_ank3 entry as basal and retain all existing exit routes.

Vary nuclear GEF at equal cytosolic beta-catenin and nuclear
GDP-Rap1A pulse. Compare cadherin capture and KDM2A tagging.
A retained GTP displaces one GDP, hydrolysis releases one Pi.
Track total Rap1A across both states. No Ran consumed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs import expression_sources
from runs.contributions.l06_ank3 import beta, client
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class NuclearRap(Component):
    source = (
        "Assume rapid small-solute exchange with cytosol. Borrow "
        "1/(U² T) GEF scale and 0.25/T pooled reset from BLOC-3. "
        "Use basal CTNNB1 entry 1/T as maximal extra import with "
        "1 U half response. Fixed nuclear Rap cohort, buffered water."
    )
    gef: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    soluble: Stock = reads_amount(U)
    nuclear: Stock = reads_amount(U)
    k = parameter(1 / (U * U * T), nonnegative=True)
    reset = parameter(0.25 / T, nonnegative=True)
    entry = parameter(1 / T, nonnegative=True)
    exchange = cycle(rate=k * gef * resting * donor,
                     per_cycle=[move(1, resting, active), move(1, donor, released)])
    hydrolyze = cycle(rate=reset * active, per_cycle=[move(1, active, resting), form(1, phosphate)])
    enter = flow(source=soluble, target=nuclear, rate=entry * soluble * active / (1 * U + active),
                 publish_total=True)


gef, resting, active = (cell.stock(nucleus, label, U) for label in (
    "active_rapgef5", "nuclear_rap1a_gdp", "nuclear_rap1a_gtp",
))
parts: tuple[Component, ...] = (
    NuclearRap(gef=gef, resting=resting, active=active, donor=gtp, released=gdp, phosphate=phosphate_c,
               soluble=beta, nuclear=client),
    synthesis(gef, 0 * U / T, source="Optional nuclear delivery pulse."),
    degradation(gef, 0.1 / T, source="Borrow 10 T GEF lifetime from BLOC-3."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (gef, resting, active)}


# RAPGEF5 (UniProt Q92565, GO:0005085) supplies the nucleus pool read by NuclearRap.
# Combine folding and nuclear delivery into one effective transit. Count each completed
# chain once after any delivery steps.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "RAPGEF5", gef, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
