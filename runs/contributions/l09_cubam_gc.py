"""R-HSA-209760, PMID 11085925. Renal proximal tubule only.
Allow Cubam-first capture alongside l11_lrp2 direct capture, both
drawing the same filtered GC:25(OH)D. One cargo per Cubam, then
one megalin and one DAB2. Release both receptors to existing return
routes before lysosomal delivery. No conversion to active vitamin.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions import l06_cubam as cub, l11_lrp2 as meg
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RenalCarriage(Component):
    source = (
        "Borrow megalin 1 T capture at unit partners and 2 T residence. "
        "Resolve DAB2 loading at the Cubam unit recruitment scale. "
        "Return pit after 1 T. Borrow CBLIF 1 T endosome transit."
    )
    receptor: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    joint: Stock = reads_amount(U)
    coated: Stock = reads_amount(U)
    pit: Stock = reads_amount(U)
    cub_return: Stock = reads_amount(U)
    meg_return: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=capture * receptor * cargo,
                 per_cycle=[move(1, receptor, loaded), spend(1, cargo)])
    detach = cycle(rate=escape * loaded, per_cycle=[move(1, loaded, receptor), form(1, cargo)])
    pair = cycle(rate=capture * loaded * partner, per_cycle=[move(1, loaded, joint), spend(1, partner)])
    unpair = cycle(rate=escape * joint, per_cycle=[move(1, joint, loaded), form(1, partner)])
    load = cycle(rate=capture * joint * pit, per_cycle=[move(1, joint, coated), spend(1, pit)])
    enter = cycle(rate=transit * coated,
                  per_cycle=[move(1, coated, inside), form(1, cub_return), form(1, meg_return), form(1, pit)],
                  publish_extent=True)
    deliver = flow(source=inside, target=lumen, rate=transit * inside, publish_total=True)


loaded = cell.stock(cytosol, "cubam_gc_calcidiol", U)
joint = cell.stock(cytosol, "lrp2_cubam_gc_calcidiol", U)
coated = cell.stock(cytosol, "pit_lrp2_cubam_gc_calcidiol", U)
lumen = cell.stock(lysosome, "lysosomal_gc_calcidiol", U)
parts: tuple[Component, ...] = (
    Access(pool=cub.surface).named("surface_cubam_access"),
    Access(pool=meg.surface).named("apical_lrp2_access"),
    Access(pool=loaded).named("cubam_gc_access"),
    Access(pool=joint).named("lrp2_cubam_gc_access"),
    RenalCarriage(receptor=cub.surface, cargo=meg.bound, loaded=loaded, partner=meg.surface,
                  joint=joint, coated=coated, pit=cub.pit, cub_return=cub.internal, meg_return=meg.returning,
                  inside=meg.internal, lumen=lumen),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (loaded, joint, coated, lumen)}
