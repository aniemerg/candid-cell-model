"""PDE6D carries processed KRAS4B and ARL2-GTP releases it for the membrane.

With a pro-KRAS pulse vary free PDE6D or mobile ARL2-GTP and compare
ER-held KRAS methyl ester, the soluble carrier complex and membrane
KRAS-GDP offered to exchange. Carrier held on KRAS is not available
for INPP5E, RHEB, RAB13 or RAP2A, and each release spends one ARL2-GTP
that RHEB release also uses. Count KRAS across ester, complex and
membrane forms and PDE6D across free, loaded and recycling forms.
Without ARL2-GTP the complex only exchanges with the ER pool.
Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_pde6d import carrier
from runs.contributions.l05_kras import off
from runs.contributions.l07_ras_caax import esters
from runs.contributions.l12_rheb_pde6d import recycling, switch
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class KrasCarrierRoute(Component):
    source = (
        "R-HSA-9647980 P01116-2 with O43924, event reference "
        "PMID 21779505. Chandra et al. 2012 Nat Cell Biol 14:148 PDEdelta "
        "solubilizes farnesylated Ras and sustains its plasma membrane "
        "enrichment, Schmick et al. 2014 Cell 157:459 KRas reaches the "
        "plasma membrane by solubilization, ARL2-dependent perinuclear "
        "release, trapping and vesicular transport. PMID 22002721 "
        "ARL2-GTP displaces farnesylated cargo from PDEdelta. Borrow "
        "the l01_pde6d 1/(U T) capture and displacement. Assume 2 T "
        "spontaneous residence since farnesyl binding alone is weak, "
        "affinities reported in the micromolar range are not mapped to "
        "U. Recycling endosome trapping and vesicle transport after "
        "release are lumped into arrival at the membrane GDP pool. The "
        "ARL2-GTP:PDE6D product joins the l12_rheb_pde6d recycle step, "
        "which returns carrier, ARL2-GDP and phosphate. Only the "
        "methyl ester is a client, so ICMT still gates the route. "
        "HRAS and NRAS use of PDE6D after depalmitoylation is omitted."
    )
    cargo: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    switch: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    recycling: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    displacement = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=capture * cargo * carrier,
                 per_cycle=[spend(1, cargo), spend(1, carrier), form(1, loaded)])
    unbind = cycle(rate=release * loaded,
                   per_cycle=[spend(1, loaded), form(1, cargo), form(1, carrier)])
    deliver = cycle(
        rate=displacement * loaded * switch,
        per_cycle=[spend(1, loaded), spend(1, switch), form(1, delivered), form(1, recycling)],
        publish_extent=True,
    )


loaded = cell.stock(cytosol, "pde6d_farnesyl_kras_methyl_ester", U)
parts: tuple[Component, ...] = (
    KrasCarrierRoute(cargo=esters["kras"], carrier=carrier, loaded=loaded, switch=switch,
                     delivered=off, recycling=recycling).named("l11b_kras_pde6d_route"),
)
start: dict[Stock, Quantity] = {loaded: 0 * U}
