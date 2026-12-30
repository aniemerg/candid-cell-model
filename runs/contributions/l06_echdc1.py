"""At fixed butyryl input compare ACC1 malonyl production and
repeat ATP demand across ECHDC1. Each proofreading cycle returns
the same four-carbon ester plus CO2. The bicarbonate carbon and
ATP cost were already charged when ACC1 formed carboxybiotin.
Keep mitochondrial C4 esters physically separate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs import expression_sources
from runs.contributions.l03_bbox1 import gas
from runs.contributions.l05_acaca import active, charged
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class EsterProofreading(Component):
    source = (
        "Q9NTX5 RHEA:32131 PMID 22016388, low butyryl side reaction "
        "of acetyl-CoA carboxylase and mammalian ECHDC1 activity. "
        "Assume ACC1 produces the accessible 2S form at 1 percent "
        "of the normal maximal 2/T transfer, illustrative 1 U C4 "
        "midpoint. Assume 1 T dilute repair at unit enzyme, buffered "
        "protons. Leave malonyl-CoA untouched."
    )
    charged: Stock = reads_amount(U)
    holo: Stock = reads_amount(U)
    short: Stock = reads_amount(U)
    extended: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    leak = parameter(0.02 / T, nonnegative=True)
    correction = parameter(1 / (U * T), nonnegative=True)
    side = cycle(rate=leak * charged * short / (1 * U + short),
                 per_cycle=[move(1, charged, holo), move(1, short, extended)], publish_extent=True)
    repair = cycle(rate=correction * enzyme * extended,
                   per_cycle=[move(1, extended, short), form(1, gas)], publish_extent=True)


enzyme, short, extended = (cell.stock(cytosol, name, U) for name in (
    "active_echdc1", "butyryl_coa", "s_ethylmalonyl_coa",
))
parts: tuple[Component, ...] = (
    EsterProofreading(charged=charged, holo=active, short=short, extended=extended, enzyme=enzyme, gas=gas),
    Access(pool=charged).named("acc1_carboxybiotin_access"),
    synthesis(enzyme, 0 * U / T, source="Optional active cytosolic ECHDC1 input."),
    degradation(enzyme, 0.05 / T, source="Borrow 20 T free ACC1 residence."),
)
start: dict[Stock, Quantity] = {enzyme: 0 * U, short: 0 * U, extended: 0 * U}


# ECHDC1 (UniProt Q9NTX5, RHEA:32131) supplies the cytosol pool read by EsterProofreading.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "ECHDC1", enzyme, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
