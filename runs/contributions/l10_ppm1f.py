"""In a preactivated PAK1 pulse, increase PPM1F at matched Rac1 and
CDC42 inputs. Both stathmin marking and LIMK activation lose access
to the same kinase cohort. One phosphate returns for every competent
unit inactivated. Include retirement of both forms in PAK1 balance.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs import expression_sources
from runs.contributions.l01_bmp_pak import pak
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PakInactivation(Component):
    source = (
        "P49593 POPX2. PMID 11864573 supports dephosphorylation "
        "and inactivation of PAK. Assume accessible, activation-marked "
        "PAK1 in this conditional pulse and one decisive phosphate "
        "despite multisite regulation. No reactivation over the pulse. "
        "Buffer metal and water. Choose 1/T hazard at unit phosphatase, "
        "tenfold faster than kinase retirement."
    )
    enzyme: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    reset = cycle(rate=activity * enzyme * kinase,
                  per_cycle=[move(1, kinase, resting), form(1, pi)], publish_extent=True)


active = cell.stock(cytosol, "active_ppm1f", U)
resting = cell.stock(cytosol, "deactivated_pak1", U)
route = PakInactivation(enzyme=active, kinase=pak, resting=resting, pi=phosphate_c)
parts: tuple[Component, ...] = (
    route, Access(pool=pak).named("competent_pak1_access"),
    synthesis(active, 0 * U / T, source="Optional PAK-accessible phosphatase pulse."),
    degradation(active, 0.1 / T, source="Borrow 10 T PAK1 lifetime."),
    degradation(resting, 0.1 / T, source="Assume unchanged retirement after inactivation."),
)
start: dict[Stock, Quantity] = {active: 0 * U, resting: 0 * U}


# PPM1F (UniProt P49593, RHEA:20629) supplies the cytosol pool read by PakInactivation.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "PPM1F", active, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
