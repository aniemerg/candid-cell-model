"""GRK6-marked ADRB2 competes with V2R for ARRB2 and with gravin for cargo.

Compare Gs recovery and AVPR2 entry with fixed arrestin. Selected,
captured and internalized each hold one receptor phosphate and one
ARRB2. Only captured holds a complete l11_aak1 neck.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l08_ap1b import lattice
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_aak1 import neck, bud, amph, dynamin, membrane
from runs.contributions.l11_avpr2_arrb import arrestin
from runs.contributions.l11_ubqln2 import ArrestinSelection, epn1, occupied
from runs.contributions.l11_gapvd1 import coated
from runs.contributions.l11_grk6 import marked
from runs.contributions.l12_adrb2 import internal
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AdrenergicArrestin(Component):
    source = (
        "Reactome R-HSA-8866269 and R-HSA-8866283 PMID 8837779 and "
        "10097102 ADRB2 arrestin-dependent AP2 recruitment. Assume "
        "one ARRB2 per GRK6-marked receptor outside the gravin cohort. "
        "Borrow gravin encounter and 2/T access. Lump post-entry "
        "arrestin release and phosphatase action with a 1 T delay. "
        "No sustained arrestin sequestration for this class A cargo."
    )
    receptor: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    selected: Stock = reads_amount(U)
    entered: Stock = reads_amount(U)
    endosome: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(receptor, capacity=ceiling * receptor, grant=proportional)
    bind = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    recruit = cycle(rate=bind * receptor * free,
                    per_cycle=[move(1, receptor, selected), spend(1, free)], publish_extent=True)
    recover = cycle(rate=release * entered,
                    per_cycle=[move(1, entered, endosome), form(1, free), form(1, pi)], publish_extent=True)


selected, captured, entered = (
    cell.stock(cytosol, name, U) for name in (
        "p_adrb2_arrb2", "p_adrb2_arrb2_neck", "internal_p_adrb2_arrb2",
    )
)
parts: tuple[Component, ...] = (
    AdrenergicArrestin(receptor=marked, free=arrestin, selected=selected, entered=entered,
                       endosome=internal, pi=phosphate_c),
    ArrestinSelection(epsin1=epn1, inhibited=occupied, surface=selected, pit=neck, captured=captured, internal=entered, membrane=bud,
                      patch=coated, epsin=membrane, coat=lattice, adaptor=amph, team=dynamin,
                      donor=gtp, released=gdp, pi=phosphate_c).named("adrb2_arrb2_entry"),
)
start: dict[Stock, Quantity] = {selected: 0 * U, captured: 0 * U, entered: 0 * U}
