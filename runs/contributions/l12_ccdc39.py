"""Reactome R-HSA-9993520. Conditional epithelial motile cilium.

PMC6936269 Fig 1 resolves periodic CCDC39/40 contacts at the bases of
RS1 and RS2 in algal doublets. Transfer the positioning role to the
human ciliary repeat and assume permissive remaining spoke components.
A slot is a vacant external position on a pre-existing MIP-containing
outer doublet, not extra polymer or an exclusive tektin binding site.
Use the stable-track scenario of l12_saxo1 during assembly.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_dynein2 import cilium
from runs.contributions.l12_spokes import spokes
from runs.nuclear_inventory import cell


class DoubletOrganization(Component):
    source = (
        "Assume one CCDC39:CCDC40 heterodimer per functional repeat. "
        "Pool insertion of a delivered spoke set at the occupied repeat. "
        "Use l12_tekt2 illustrative 1 T capture at unit partners and "
        "0.1/T ruler release before spoke docking. Treat completed units "
        "as stable and count them in the shared effective spoke pool, "
        "which indexes beat demand at the cytosolic boundary."
    )
    short: Stock = reads_amount(U)
    long: Stock = reads_amount(U)
    ruler: Stock = reads_amount(U)
    slots: Stock = reads_amount(U)
    aligned: Stock = reads_amount(U)
    incoming: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    pair = parameter(1 / (U * T), nonnegative=True)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.1 / T, nonnegative=True)
    insertion = parameter(1 / (U * T), nonnegative=True)
    assemble = cycle(rate=pair * short * long,
                     per_cycle=[spend(1, short), spend(1, long), form(1, ruler)])
    align = cycle(rate=association * ruler * slots,
                  per_cycle=[move(1, slots, aligned), spend(1, ruler)])
    detach = cycle(rate=release * aligned,
                   per_cycle=[move(1, aligned, slots), form(1, ruler)])
    attach = cycle(rate=insertion * aligned * incoming,
                   per_cycle=[move(1, aligned, complete), spend(1, incoming)], publish_extent=True)


ccdc39, ccdc40, ruler, slots, aligned, incoming = (
    cell.stock(cilium, name, U) for name in (
        "available_ccdc39", "available_ccdc40", "ccdc39_ccdc40", "mip_doublet_repeat_slots",
        "doublet_ccdc39_ccdc40", "undocked_spoke_sets",
    )
)
route = DoubletOrganization(short=ccdc39, long=ccdc40, ruler=ruler, slots=slots,
                            aligned=aligned, incoming=incoming, complete=spokes)
parts: tuple[Component, ...] = (route,)
# Compare beat demand with fixed arm supply and limiting CCDC40. Count
# slots + aligned + added spokes and each chain in ruler, aligned and added spokes.
start: dict[Stock, Quantity] = {s: 0 * U for s in (ccdc39, ccdc40, ruler, slots, aligned, incoming)}
