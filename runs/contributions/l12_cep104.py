"""PMID 32453716, doi:10.1038/s41594-025-01483-y Fig 7. Purified
tip factors show slow growth with TOGARAM1 counteracting CEP104
pausing. Follow one possible advance at a shared primary cilium
end. Occupancy represents contact with the same end, without
requiring a stable heterodimer. Restrict to ends without KIF7.

At matched CEP104 and seeds compare IFT cargo use and extension
with or without local TOGARAM1. Each contact retains an existing
tip, the second also holds TOGARAM1. Growth commits one delivered
dimer to extended with nucleotide buffered as in l12_kif7.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, form, spend, parameter, reads_amount
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_kif7 import cilium, tip, extended, cargo
from runs.nuclear_inventory import cell


class TipContact(BAF45Binding):
    source = (
        "Assume 1/(U T) encounters as for KIF7 and 2 T dwell. "
        "Model full pause until partner recruitment or dissociation."
    )


class SlowAdvance(Component):
    source = (
        "Assume one quarter of the open-end l12_kif7 rate. In vitro "
        "micrometers per minute do not calibrate the one-site pulse. "
        "Return both contacts at completion of the tracked step."
    )
    joint: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    finished: Stock = reads_amount(U)
    brake: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    growth = parameter(0.25 / (U * T), nonnegative=True)
    advance = cycle(rate=growth * joint * delivered, publish_extent=True,
                    per_cycle=[move(1, joint, finished), spend(1, delivered),
                               form(1, brake), form(1, partner)])


brake, partner, paused, joint = states = tuple(cell.stock(cilium, name, U) for name in (
    "tip_cep104", "tip_togaram1", "cep104_paused_end", "cep104_togaram1_end",
))
parts: tuple[Component, ...] = (
    TipContact(scaffold=tip, partner=brake, assembled=paused).named("cep104_pause"),
    TipContact(scaffold=paused, partner=partner, assembled=joint).named("togaram1_arrival"),
    Access(pool=paused).named("cep104_end_access"),
    Access(pool=joint).named("togaram1_end_access"),
    SlowAdvance(joint=joint, delivered=cargo, finished=extended, brake=brake, partner=partner),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
