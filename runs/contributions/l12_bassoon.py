"""PMID 19380881: Bassoon binds DLC1/2 and supports retrograde
transport of Piccolo-Bassoon carriers. Isolate one return leg of
bidirectional traffic in a DYNLL2 pulse. Compare BICD2 delivery and
GKAP bridging as axonal cargo varies. One carrier per state, one
accessory DYNLL2 dimer in paired and moving, one motor and dynactin
only during movement. Arrival ends the trace before another run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_dynll import sites
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_dynactin import dynein, dynactin, atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BassoonContact(SkaPairing):
    source = (
        "Assume one functional DLC2 encounter per vesicle, separate "
        "from resident motor light chains. Borrow AMBRA1 1/(U T) "
        "capture and 2 T residence. Additional DLC sites unresolved."
    )


class AxonalReturn(Component):
    source = (
        "Permissive tracks and motor activation factors. Borrow BICD2 "
        "0.5/(U² T) loading and 1 T at unit ATP for one effective "
        "retrograde trip with all partners returned on arrival."
    )
    pair: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    moving: Stock = reads_amount(U)
    proximal: Stock = reads_amount(U)
    light: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    load = parameter(0.5 / (U * U * T), nonnegative=True)
    step = parameter(1 / (U * T), nonnegative=True)
    engage = cycle(rate=load * pair * motor * scaffold,
                   per_cycle=[move(1, pair, moving), spend(1, motor), spend(1, scaffold)])
    arrive = cycle(rate=step * moving * atp, publish_extent=True,
                   per_cycle=[move(1, moving, proximal), form(1, motor), form(1, scaffold),
                              form(1, light), move(1, atp, adp), form(1, pi)])


cargo, paired, moving, proximal = (cell.stock(cytosol, "bassoon_ptv_" + name, U)
                                  for name in ("axonal", "dlc2", "returning", "proximal"))
parts: tuple[Component, ...] = (
    BassoonContact(first=cargo, second=sites, pair=paired),
    Access(pool=paired).named("bassoon_dlc2_access"),
    AxonalReturn(pair=paired, motor=dynein, scaffold=dynactin, moving=moving, proximal=proximal,
                 light=sites, atp=atp_c, adp=adp_c, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (cargo, paired, moving, proximal)}
