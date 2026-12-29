"""PMID 21402783, cultured podocytes. MYO1C interacts with nephrin
and promotes surface delivery of Neph1 (KIRREL1). Restrict positive
delivery to KIRREL1. Surface NPHS1 dimers are a separate finite input.
R-HSA-373747 provides the clustered context for l10_nephrin.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.destinations import filament
from runs.contributions.l11_myo1c import motor
from runs.contributions.l10_nephrin import sites
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SlitContact(Component):
    source = (
        "Use KIRREL1 allotments sufficient for one clustered nephrin "
        "dimer, with exact partner number unresolved. Assume one motor "
        "per carrier and one effective ATP per actin-dependent trip. "
        "Borrow MYO1C unit rates. Assume 1 T clustering at unit partners "
        "and six exposed NCK motifs per dimer in the full-access limit. "
        "No disassembly over the phosphorylation pulse."
    )
    free: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    track: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    motifs: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(free, capacity=limit * free, grant=proportional)
    exits = share(loaded, capacity=limit * loaded, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    load = cycle(rate=capture * free * cargo, per_cycle=[move(1, cargo, loaded), spend(1, free)])
    detach = cycle(rate=off * loaded, per_cycle=[move(1, loaded, cargo), form(1, free)])
    deliver = cycle(rate=activity * loaded * track * atp,
                    per_cycle=[move(1, loaded, surface), form(1, free), move(1, atp, adp), form(1, pi)])
    cluster = cycle(rate=capture * surface * dimer,
                    per_cycle=[spend(1, surface), spend(1, dimer), form(6, motifs)], publish_extent=True)


cargo, loaded, surface, dimer = (
    cell.stock(cytosol, name, U) for name in (
        "kirrel1_carrier_sets", "myo1c_kirrel1", "surface_kirrel1_sets", "unclustered_nphs1_dimers",
    )
)
parts: tuple[Component, ...] = (
    SlitContact(free=motor, cargo=cargo, loaded=loaded, track=filament, surface=surface,
                dimer=dimer, motifs=sites, atp=atp_c, adp=adp_c, pi=phosphate_c),
)
# Vary motor at fixed dimer input and follow NCK1 recruitment. Divide
# new free, phosphorylated and NCK-bound motifs by six for dimer balance.
start: dict[Stock, Quantity] = {s: 0 * U for s in (cargo, loaded, surface, dimer)}
