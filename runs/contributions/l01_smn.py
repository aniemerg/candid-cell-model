"""An optional cytoplasmic U1 cohort feeds both nuclear recognition routes.

Supply exported U1 RNA. Count RNA in precursor, assembled and imported
particles. One Sm set is retained in each loaded, assembled or imported
unit. Free plus loaded SMN changes only by supply and retirement.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions.l04_u1 import free_u1
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class SmLoading(Component):
    source = (
        "CPX-6031 Description, unresolved (0) counts. PMC4547896 human "
        "reconstitution supports staged Sm loading before U1 assembly. "
        "Pool preprocessed Sm proteins as one complete allotment. Assume "
        "one assembly slot per active SMN complex, mean capture time 1 T "
        "at unit supply. Unoccupied SMN alone is retired."
    )
    smn: Stock = reads_amount(U)
    sm: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(smn, capacity=ceiling * smn, grant=proportional)
    load = cycle(rate=association * smn * sm,
                 per_cycle=[spend(1, smn), spend(1, sm), form(1, loaded)])


class U1Delivery(Component):
    source = (
        "doi:10.1038/ncb1101-945 cell-free extract ATP dependence. "
        "Assume one net ATP per assisted completion, phosphate implicit, "
        "without assigning ATPase activity to SMN itself. Assume one "
        "completion per loaded slot per T at unit RNA and ATP. Pool cap "
        "maturation, import and nuclear finishing into a second 1 T delay."
    )
    loaded: Stock = reads_amount(U)
    smn: Stock = reads_amount(U)
    rna: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    nuclear: Stock = reads_amount(U)
    completion = parameter(1 / (U * U * T), nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    assemble = cycle(
        rate=completion * loaded * rna * atp,
        per_cycle=[spend(1, loaded), spend(1, rna), spend(1, atp),
                   form(1, smn), form(1, particle), form(1, adp)],
    )
    deliver = flow(source=particle, target=nuclear, rate=transit * particle, publish_total=True)


smn = cell.stock(cytosol, "smn_available", U)
sm = cell.stock(cytosol, "prepared_sm_sets", U)
loaded = cell.stock(cytosol, "smn_loaded_sm", U)
rna = cell.stock(cytosol, "exported_u1_rna", U)
particle = cell.stock(cytosol, "assembled_cytoplasmic_u1", U)
loading = SmLoading(smn=smn, sm=sm, loaded=loaded)
delivery = U1Delivery(loaded=loaded, smn=smn, rna=rna, atp=atp_c, adp=adp_c,
                      particle=particle, nuclear=free_u1)
supply = synthesis(smn, 0.01 * U / T, source="Assume effective assembly balancing 0.25 U free.")
loss = degradation(smn, 0.04 / T, source="Assume free complex lifetime 25 T.")
parts: tuple[Component, ...] = (supply, loss, loading, delivery)
# Four Sm sets per slot initially, requiring reuse for full delivery.
start: dict[Stock, Quantity] = {smn: 0.25 * U, sm: 1 * U, loaded: 0 * U, rna: 0 * U, particle: 0 * U}
