"""The AVP–phospho-V2R–ARRB2 complex competes for AP2 necks.

Compare KIAA0319 entry and GAPVD1 loading at matched pit supply.
Count one AVP, V2R, receptor phosphate and arrestin from binding through
internalization. Captured additionally holds a full l11_aak1 neck.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l08_ap1b import lattice
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_aak1 import neck, bud, amph, dynamin, membrane
from runs.contributions.l11_avpr2_grk import marked
from runs.contributions.l11_gapvd1 import coated
from runs.contributions.l11_ubqln2 import ArrestinSelection, epn1, occupied
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class V2Recruitment(Component):
    source = (
        "Reactome R-HSA-8866283 PMID 15671180 agonist-dependent V2R "
        "arrestin recruitment. Select ARRB2, assume stable association "
        "through entry, 1/T encounter at unit partners and 2/T free access."
    )
    receptor: Stock = reads_amount(U)
    arrestin: Stock = reads_amount(U)
    selected: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(arrestin, capacity=limit * arrestin, grant=proportional)
    association = parameter(1 / (U * T), nonnegative=True)
    recruit = cycle(rate=association * receptor * arrestin,
                    per_cycle=[move(1, receptor, selected), spend(1, arrestin)], publish_extent=True)


arrestin, selected, captured, internal = (
    cell.stock(cytosol, name, U) for name in (
        "available_arrb2", "avp_p_avpr2_arrb2", "avp_p_avpr2_arrb2_neck", "internal_avp_p_avpr2_arrb2",
    )
)
parts: tuple[Component, ...] = (
    V2Recruitment(receptor=marked, arrestin=arrestin, selected=selected),
    ArrestinSelection(epsin1=epn1, inhibited=occupied, surface=selected, pit=neck, captured=captured, internal=internal, membrane=bud,
                      patch=coated, epsin=membrane, coat=lattice, adaptor=amph, team=dynamin,
                      donor=gtp, released=gdp, pi=phosphate_c),
    synthesis(arrestin, 0 * U / T, source="Optional ARRB2 pulse."),
    degradation(arrestin, 0.05 / T, source="Borrow ARRB1 free lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (arrestin, selected, captured, internal)}
