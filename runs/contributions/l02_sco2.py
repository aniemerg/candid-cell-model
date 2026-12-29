"""O43819. PMC4586878 reconstitution with a humanized COX II domain
supports Cu(I)-SCO2 reduction before two Cu(I) donations by SCO1.
Use the IMS-facing tail after COX18 orientation. In the resolved
comparison set l03_timm23_sort.copper to zero. Its bulk route and this
COX17-fed route draw on disjoint copper inputs and compete for clients.
No separate supply of exposed chains. COA6 support remains implicit.
R-HSA-9865441, PMID 35750769. Select a COX16-bound subassembly,
without assuming all reported interactors coexist. PMID 29381136
supports COX16 recruitment of SCO1 to COX2. Use one IMS-facing
COX16 per COX20:COX2 and one loaded SCO1 at a time. Count a single
Cu(I) in the first donor-bound state without asserting stability
of partially metallated COX2. Release both donors at completion.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_cox17 import holo
from runs.contributions.l03_timm23_sort import exposed, competent, cox20
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class CuaReduction(Component):
    source = (
        "Assume maintained Cu-SCO2 active units with one finite reducing "
        "pair per disulfide including catalyst regeneration. Leave electron "
        "donor identity open. Borrow one T per unit-input step from COX18 "
        "and allow both loading routes at unit demand. Treat CuA insertion "
        "as concerted after recruitment of the two copper donors."
    )
    enzyme: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    reducing: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    apo: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    protector: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(client, capacity=limit * client, grant=proportional)
    reduction = parameter(1 / (U * U * T), nonnegative=True)
    delivery = parameter(1 / (U * T), nonnegative=True)
    slots = share(scaffold, capacity=limit * scaffold, grant=proportional)
    donors = share(loaded, capacity=limit * loaded, grant=proportional)
    reduce = cycle(rate=reduction * enzyme * client * reducing,
                   per_cycle=[move(1, client, ready), move(1, reducing, spent)], publish_extent=True)
    recruit = cycle(rate=delivery * ready * scaffold,
                    per_cycle=[move(1, ready, docked), spend(1, scaffold)])
    capture = cycle(rate=delivery * docked * loaded,
                    per_cycle=[move(1, docked, first), spend(1, loaded)])
    insert = cycle(rate=delivery * first * loaded,
                   per_cycle=[move(1, first, product), spend(1, loaded), form(2, apo),
                              form(1, scaffold), form(1, protector)], publish_extent=True)


active, reducing, spent, ready, apo = (
    cell.stock(matrix, "ims_" + label, U) for label in (
        "active_cu_sco2", "sco2_reducing_pairs", "sco2_spent_pairs",
        "cox20_co2_dithiol", "sco1_apo_dithiol",
    )
)
scaffold = cell.stock(matrix, "ims_cox16", U)
docked = cell.stock(matrix, "ims_cox16_cox20_co2", U)
first = cell.stock(matrix, "ims_cox16_cox20_co2_sco1_cui", U)
parts: tuple[Component, ...] = (
    CuaReduction(enzyme=active, client=exposed, reducing=reducing, spent=spent, ready=ready,
                 scaffold=scaffold, docked=docked, first=first,
                 loaded=holo, apo=apo, product=competent, protector=cox20),
    synthesis(scaffold, 0.05 * U / T, source="Assume unit free COX16 before client arrival."),
    degradation(scaffold, 0.05 / T, source="Borrow free COX20 lifetime."),
    synthesis(active, 0.05 * U / T, source="Balanced arrival including structural copper at 1 U."),
    degradation(active, 0.05 / T, source="Borrow COX20 20 T lifetime with copper leaving."),
)
# At matched reducing pairs vary COX17 input. Compare COX20 availability.
# Ready, docked and first each hold one COX20. Count first in SCO1 and copper totals.
start: dict[Stock, Quantity] = {scaffold: 1 * U, docked: 0 * U, first: 0 * U, active: 1 * U, reducing: 0 * U, spent: 0 * U, ready: 0 * U, apo: 0 * U}
