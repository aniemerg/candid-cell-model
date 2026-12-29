"""Optional sensory neuron pulse. Compare sodium entry at fixed
TRPA1 and TRPV1 supply as free TMEM100 varies. Both paired states
hold one pore of each kind. Preserve TRPV1 gating during association.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions import l05_trpv1 as tr
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SensoryContact(Component):
    source = (
        "Q9NV29 PMID 25640077 mouse sensory neurons and heterologous "
        "recordings support weaker TRPA1-TRPV1 association with TMEM100. "
        "Assume one pore each, contact only from closed TRPV1 at 1/(U T), "
        "basal 0.5/T escape. Rapid TMEM100 equilibration, negligible "
        "depletion, assumed twofold maximum escape at 1 U half-response. "
        "Keep TRPV1 flux unchanged. Model only sodium component of TRPA1 "
        "at fixed permissive drive with half TRPV1 sodium coefficient, "
        "half again during contact. No synthesis or loss over pulse."
    )
    regulator: Stock = reads_amount(U)
    pore: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    conducting: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    calcium: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    contact = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    drive = parameter(0.25 / (U * T), nonnegative=True)
    bind = cycle(rate=contact * mobile * pore,
                 per_cycle=[move(1, mobile, held), spend(1, pore)])
    leave = cycle(rate=release * held * (1 + regulator / (1 * U + regulator)),
                  per_cycle=[move(1, held, mobile), form(1, pore)])
    gate = flow(source=held, target=conducting, rate=tr.pulse.stimulus * tr.pulse.opening * held)
    close = flow(source=conducting, target=held, rate=tr.pulse.closing * conducting)
    ca = flow(source=bath, target=calcium, rate=tr.pulse.ca_flux * conducting * bath)
    na = flow(source=outside, target=inside, rate=tr.pulse.na_flux * conducting * outside)
    entry = flow(source=outside, target=inside,
                 rate=drive * (pore + 0.5 * (held + conducting)) * outside, publish_total=True)


regulator, pore, held, conducting = stocks = tuple(cell.stock(cytosol, name, U) for name in (
    "surface_tmem100", "surface_trpa1", "trpa1_closed_trpv1", "trpa1_open_trpv1"))
parts: tuple[Component, ...] = (
    SensoryContact(regulator=regulator, pore=pore, mobile=tr.closed, held=held, conducting=conducting,
                   bath=tr.bath, calcium=tr.calcium, outside=tr.sodium_out, inside=tr.sodium_in),
    Access(pool=held).named("trpa1_trpv1_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in stocks}
