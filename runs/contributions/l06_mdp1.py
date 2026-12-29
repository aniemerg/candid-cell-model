"""Follow a finite protein fructosamine-6-phosphate cohort.
Count sites across both phospho forms, fructosamine and repaired
lysine. The first phosphate originates on the incoming sugar and
the second from ATP. Use a hexose fragment distinct from pentosone.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l12_fn3k import RibulosamineRepair, active, restored, atp_c, adp_c, phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class FructosamineUnmask(Component):
    source = (
        "Q86V88 PMID 16670083 skeletal muscle purification and protein "
        "fructosamine-6-phosphatase assays. Use this substrate rather "
        "than assigning a generic phosphotyrosine client. Buffer Mg "
        "and water. Assume 1/T dilute hydrolysis at unit enzyme."
    )
    enzyme: Stock = reads_amount(U)
    six: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U*T), nonnegative=True)
    expose = cycle(rate=activity * enzyme * six,
                   per_cycle=[move(1, six, bare), form(1, pi)], publish_extent=True)


class FructosamineRepair(RibulosamineRepair):
    source = (
        "PMID 16670083 proposed sequential MDP1/FN3K route. Transfer "
        "l12_fn3k unit-input kinase rate and illustrative 1 T adduct "
        "half-life to fructosamine in the dilute limit. Assume rapid "
        "fragment release as 3-deoxyglucosone and buffered protons."
    )


enzyme, six, bare, three, fragment = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "active_mdp1", "fructosyl_lysine_6p", "fructosyl_lysine", "fructosyl_lysine_3p", "deoxyglucosone_3",
    )
)
parts: tuple[Component, ...] = (
    synthesis(enzyme, 0.05 * U/T, source="Assume steady 1 U reference as for FN3K."),
    degradation(enzyme, 0.05/T, source="Borrow FN3K lifetime of 20 T."),
    FructosamineUnmask(enzyme=enzyme, six=six, bare=bare, pi=phosphate_c),
    FructosamineRepair(kinase=active, damaged=bare, marked=three, restored=restored,
                       fragment=fragment, atp=atp_c, adp=adp_c, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
start[enzyme] = 1 * U
