"""Compare TFRC recycling and Rab12 diversion with ERC entry enabled
at matched early endosome PI3P. Track receptor and apo-transferrin
through transit. Iron has already been released. Return the PI3P to
its early endosome pool after peripheral cargo unloading.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_tfr2 import returning1, tfrc, apo
from runs.contributions.l06_ift74 import polymer
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_inpp4a import product
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class EndosomalReturn(Component):
    source = (
        "PMIDs 15882625 and 17641687, KIF16B plus-end transport and "
        "PI3P-dependent endosome binding. Use the shared early PI3P "
        "regardless of its biosynthetic route. One accessible lipid "
        "equivalent and one motor per TFRC tracer. Assume rapid peripheral "
        "fusion, one ATP budget unit per trip, 1 T loading and travel "
        "at unit inputs as for Rab15 capture. Allow 2 T escape before "
        "delivery. No absolute travel distance inferred."
    )
    motor: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    moving: Stock = reads_amount(U)
    track: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    apo: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    motors = share(motor, capacity=limit * motor, grant=proportional)
    lipids = share(lipid, capacity=limit * lipid, grant=proportional)
    exits = share(moving, capacity=limit * moving, grant=proportional)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    transit = parameter(1 / (U * U * T), nonnegative=True)
    load = cycle(rate=capture * cargo * motor * lipid,
                 per_cycle=[move(1, cargo, moving), spend(1, motor), spend(1, lipid)])
    abort = cycle(rate=escape * moving,
                  per_cycle=[move(1, moving, cargo), form(1, motor), form(1, lipid)])
    return_cargo = cycle(rate=transit * moving * track * atp,
                         per_cycle=[move(1, moving, receptor), form(1, apo), form(1, motor),
                                    form(1, lipid), move(1, atp, adp), form(1, pi)], publish_extent=True)


motor = cell.stock(cytosol, "active_kif16b", U)
moving = cell.stock(cytosol, "kif16b_pi3p_tfrc_apo", U)
parts: tuple[Component, ...] = (
    EndosomalReturn(motor=motor, lipid=product, cargo=returning1, moving=moving, track=polymer,
                    receptor=tfrc, apo=apo, atp=atp_c, adp=adp_c, pi=phosphate_c).named("kif16b_endosomalreturn"),
    synthesis(motor, 0 * U / T, source="Optional endosome-competent KIF16B supply."),
    degradation(motor, 0.05 / T, source="Assume 20 T free lifetime as for MYO5A."),
)
start: dict[Stock, Quantity] = {motor: 0 * U, moving: 0 * U}
