"""Heme-GSH-loaded PTGES2 diverts PGH2 from the HPGDS route.

Q9H7Z7 row 688612 (IEA), RHEA:48644. PMID 17585783 reports HHT
and malondialdehyde formation by GSH-heme-bound enzyme, Km 56 µM and
kcat 63/s at 37°C. Borrow the half-point as 0.56 U under the l03_hpgd
100 µM/U prostaglandin convention. No seconds conversion. Only the
loaded lyase reaction is included. Activity of other forms is unresolved.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend,
)
from runs.contributions.l02_hpgds import pgh2
from runs.contributions.l03_gower import heme
from runs.contributions.l06_cth import gsh
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PGH2Cleavage(Component):
    source = (
        "PMID 17585783. Assume stable cytosolic PTGES2 sites with net "
        "cofactor capture over 4 T. One GSH and one heme remain bound "
        "through repeated cycles. Match HPGDS unit-input loading and "
        "low-PGH2 activity, with two equivalent pools per T accessible."
    )
    vacant: Stock = reads_amount(U)
    glutathione: Stock = reads_amount(U)
    iron_complex: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    hht: Stock = reads_amount(U)
    mda: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(donor, capacity=limit * donor, grant=proportional)
    binding = parameter(1 / (U * U * T), nonnegative=True)
    half = parameter(0.56 * U, within=(0.001, 1000))
    turnover = parameter(0.56 / T, nonnegative=True)
    assemble = cycle(
        rate=binding * vacant * glutathione * iron_complex,
        per_cycle=[spend(1, vacant), spend(1, glutathione), spend(1, iron_complex), form(1, loaded)],
    )
    cleave = cycle(
        rate=turnover * loaded * donor / (half + donor),
        per_cycle=[spend(1, donor), form(1, hht), form(1, mda)],
        publish_extent=True,
    )


vacant = cell.stock(cytosol, "ptges2_vacant", U)
loaded = cell.stock(cytosol, "ptges2_heme_gsh", U)
hht = cell.stock(cytosol, "12_hht", U)
mda = cell.stock(cytosol, "malondialdehyde", U)
route = PGH2Cleavage(vacant=vacant, glutathione=gsh, iron_complex=heme,
                     loaded=loaded, donor=pgh2, hht=hht, mda=mda)
parts: tuple[Component, ...] = (route,)
# Supply vacant PTGES2 and HPGDS, PGH2 and GSH. Vary heme and compare
# PGD2. Count 20 carbons per PGH2 or PGD2, 17 per HHT and 3 per MDA.
start: dict[Stock, Quantity] = {vacant: 0 * U, loaded: 0 * U, hht: 0 * U, mda: 0 * U}
