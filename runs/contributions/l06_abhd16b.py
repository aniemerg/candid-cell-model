"""Optional ER-accessible ABHD16B fraction. Vary active enzyme at
matched PTDSS2 input and follow oleoyl-CoA use through MBOAT1. Count
one serine head throughout. Retain the unresolved released sn-1 chain
as a fatty acid equivalent without inferring its identity.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions.l02_ptdss2 import ps
from runs.contributions.l11_mboat1 import lyso
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PsPlaOne(Component):
    source = (
        "Q9H3Z7 RHEA:42212 PMID 36841071 recombinant human protein "
        "with labeled PS. ER access is a scenario assumption. Buffer "
        "water and H+. Assume dilute unit-input cleavage in 1 T. "
        "PMID 25114169 lysoGP analysis motivates separate spontaneous "
        "2-to-1 acyl migration. Assume 2 T mean delay and negligible "
        "reverse migration with rapid MBOAT1 trapping."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    sn2: Stock = reads_amount(U)
    sn1: Stock = reads_amount(U)
    activity = parameter(1 / (U*T), nonnegative=True)
    migration = parameter(0.5 / T, nonnegative=True)
    split = cycle(rate=activity * enzyme * substrate,
                  per_cycle=[move(1, substrate, sn2), form(1, acid)], publish_extent=True)
    shift = flow(source=sn2, target=sn1, rate=migration * sn2, publish_total=True)


active, acid, sn2 = (cell.stock(cytosol, name, U) for name in
                     ("er_accessible_abhd16b", "ps_sn1_fatty_acid", "er_2_acyl_lyso_ps"))
parts: tuple[Component, ...] = (
    synthesis(active, 0 * U/T, source="Conditional supply of PS-accessible ABHD16B."),
    degradation(active, 0.02/T, source="Borrow MBOAT1 lifetime of 50 T."),
    PsPlaOne(enzyme=active, substrate=ps, acid=acid, sn2=sn2, sn1=lyso),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, acid, sn2)}
