"""Compare seed formation and Golgi CDH1 export under a PI4P pulse.

Surface AP2 binding temporarily excludes kinase from Golgi cargo.
Phosphorylation supplies free PIP2 that can recruit more AP2. Count
one AP2, PIP2 and kinase in each complex, separately from products.
One ATP becomes ADP per PI4P converted.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_bdkrb2 import pip2
from runs.contributions.l05_orp6 import pm_pi4p
from runs.contributions.l06_pip5k1c import free
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l11_ap2_seed import attached
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SurfacePipKinase(Component):
    source = (
        "R-HSA-8868066 PMID 16707488 AP2 mu2 binding to PIPKI-gamma661 "
        "and endocytic function. Assume the free Golgi-accessible pool "
        "can redistribute rapidly via cytosol and includes this competent "
        "form. Bind one kinase to membrane AP2 before seed formation, "
        "protect while bound. Reuse l06_pip5k1c supply and unit kinetics "
        "for encounter and phosphate transfer. Assume 2 T residence and "
        "buffered H+ and Mg. Surface and Golgi lipids remain distinct."
    )
    kinase: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    dock = cycle(rate=binding * kinase * site,
                 per_cycle=[move(1, site, bound), spend(1, kinase)])
    leave = cycle(rate=release * bound, per_cycle=[move(1, bound, site), form(1, kinase)])
    transfer = cycle(rate=activity * bound * atp * substrate,
                     per_cycle=[move(1, substrate, product), move(1, atp, adp)], publish_extent=True)


bound = cell.stock(cytosol, "surface_ap2_pip2_pip5k1c", U)
parts: tuple[Component, ...] = (
    SurfacePipKinase(kinase=free, site=attached, bound=bound, substrate=pm_pi4p,
                     product=pip2, atp=atp_c, adp=adp_c),
)
start: dict[Stock, Quantity] = {bound: 0 * U}
