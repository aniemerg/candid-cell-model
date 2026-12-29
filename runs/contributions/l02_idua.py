"""P35475. NCBI Bookshelf NBK1934 sequential lysosomal degradation.
Use a defined IdoA2S-GlcNS end without 6-O-sulfate as an alternative
to the unspecified IDS pulse. Keep its identity until IDUA cleavage.
No inference of the next sugar in generic HS or dermatan fragments.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l09_ids import ids, idua, iduronate, sulfate, TerminalHydrolysis
from runs.contributions.l09_sgsh import sulfated
from runs.nuclear_inventory import cell


class HeparanIduronidase(Component):
    source = (
        "PMID 24036510. Count one accessible terminal iduronate per "
        "occupied enzyme. Borrow IDS dilute association, assume 1 T "
        "hydrolysis and 2/T free access including retirement. Assume "
        "water in excess. Return IDUA to both generic and defined ends."
    )
    enzyme: Stock = reads_amount(U)
    end: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    next_end: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(enzyme, capacity=limit * enzyme, grant=proportional)
    association = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=association * enzyme * end,
                 per_cycle=[move(1, end, held), spend(1, enzyme)])
    cleave = cycle(rate=turnover * held,
                   per_cycle=[move(1, held, next_end), form(1, enzyme), form(1, acid)],
                   publish_extent=True)


cap, end, held = (
    cell.stock(lysosome, name, U)
    for name in ("hs_idoa2s_glcns", "hs_idoa_glcns", "idua_hs_idoa_glcns")
)
parts: tuple[Component, ...] = (
    TerminalHydrolysis(enzyme=ids, substrate=cap, chain=end, released=sulfate).named("ids_before_glcns"),
    HeparanIduronidase(enzyme=idua, end=end, held=held, next_end=sulfated, acid=iduronate),
)
# At fixed IDS delivery vary cap. Count one iduronate per cap, end or
# held chain and one release per SGSH substrate formed. HGSNAT draws
# cytosolic acetyl-CoA before NAGLU can release GlcNAc.
start: dict[Stock, Quantity] = {cap: 0 * U, end: 0 * U, held: 0 * U}
