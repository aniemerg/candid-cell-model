"""Q7Z6J8, PMID 15749827. H10BH binds UbcH10 and a fragment
promotes cyclin B ubiquitination in vitro. Treat a competent cytosolic
UBE3D pulse as a conditional alternative initiating activity. Assume
one transferred ubiquitin permits subsequent APC/C–UBE2S extension
on the l09_fzr1 cohort. No independent degradation route.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l09_fzr1 import cyclin, charged_c, ube2c, chain
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CyclinInitiation(Component):
    source = (
        "Borrow 1/(U T) capture and 0.5/T escape from l09_btrc. "
        "Assume effective transfer in 1 T at unit charged UBE2C "
        "with rapid ligase release. Resolve no covalent E3 intermediate."
    )
    ligase: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    discharged: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=binding * substrate * ligase,
                 per_cycle=[spend(1, substrate), spend(1, ligase), form(1, held)])
    detach = cycle(rate=release * held,
                   per_cycle=[spend(1, held), form(1, ligase), form(1, substrate)])
    tag = cycle(rate=transfer * held * charged,
                per_cycle=[move(1, held, product), move(1, charged, discharged), form(1, ligase)])


active = cell.stock(cytosol, "competent_ube3d", U)
bound = cell.stock(cytosol, "ube3d_cyclin_b", U)
parts: tuple[Component, ...] = (
    CyclinInitiation(ligase=active, substrate=cyclin, held=bound, charged=charged_c,
                     discharged=ube2c, product=chain[0]),
    Access(pool=charged_c).named("charged_ube2c_access"),
    Access(pool=active).named("ube3d_access"),
    Access(pool=bound).named("ube3d_cyclin_access"),
    synthesis(active, 0 * U / T, source="Closed pulse matching the UBE2C scenario."),
    degradation(active, 0.1 / T, source="Borrow free UBE2C lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U, bound: 0 * U}


# UBE3D (UniProt Q7Z6J8, GO:0030332) supplies the cytosol pool read by CyclinInitiation.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "UBE3D", active, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
