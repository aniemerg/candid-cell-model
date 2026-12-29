"""Compare the fate of surface sterol with and without ABCA13.

Track plasma membrane, vesicle, late endosome and ER cholesterol,
including other efflux and storage products. Compare STARD3 return
and ABCG4 exposure at fixed ORP2 delivery capacity.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions.l03_osbpl2 import surface
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_stard3 import late
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class VesicleSterol(Component):
    source = (
        "Q86UQ4. PMID 33478937 mouse ABCA13 in HEK293 cells and mouse "
        "neurons support internalization into vesicles. Extrapolate to "
        "human protein, lumping endocytic capture and ATP-dependent "
        "sorting. Use RHEA:39051 one ATP per sterol as bookkeeping, "
        "without assigning leaflet specificity. Buffer H2O and H+. "
        "Assume one cohort matures into STARD3-accessible contacts "
        "with 2 T mean delay, ignoring recycling. Borrow ORP2 unit "
        "flux of 0.5 U/T at unit stocks for dilute loading."
    )
    pump: Stock = reads_amount(U)
    membrane: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    target: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    uptake = parameter(0.5 / (U * U * T), nonnegative=True)
    maturation = parameter(0.5 / T, nonnegative=True)
    load = cycle(rate=uptake * pump * membrane * atp,
                 per_cycle=[move(1, membrane, cargo), move(1, atp, adp), form(1, pi)],
                 publish_extent=True)
    deliver = flow(source=cargo, target=target, rate=maturation * cargo, publish_total=True)


pump = cell.stock(cytosol, "vesicular_abca13", U)
cargo = cell.stock(cytosol, "abca13_vesicle_cholesterol", U)
route = VesicleSterol(pump=pump, membrane=surface, cargo=cargo, target=late,
                      atp=atp_c, adp=adp_c, pi=phosphate_c)
parts: tuple[Component, ...] = (
    route,
    synthesis(pump, 0.05 * U / T, source="Assume steady vesicle delivery at 1 U."),
    degradation(pump, 0.05 / T, source="Borrow illustrative ORP2 lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {pump: 1 * U, cargo: 0 * U}
