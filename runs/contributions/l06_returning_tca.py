"""Human-GEM 2.2.0 MAR01668 (CC BY 4.0), Q14032 RHEA:47101.
Use taurine per equation. At matched returning cholate compare
BSEP-boundary TCA and GCA delivery over TauT input. Bound BAAT
holds one ester and one taurine. One cytosolic CoA returns per
TCA produced. Keep newly synthesized peroxisomal choloyl-CoA
under the separate MAR01667 branch.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l05_taurocholate import local, bile
from runs.contributions.l06_cholate_ligase import ester, ba
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell
from cellmodel import T, cycle, form, parameter, reads_amount, spend


class ReturningTaurineCapture(Component):
    source = (
        "PMID 17256745 human peroxisomal BAAT. Assume rapid access "
        "of ER-generated choloyl-CoA to BAAT as for returning GCA. "
        "Use l05_taurocholate local taurine and export, matching "
        "1 U half scales and 1 T processing. Buffer protons."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    taurine: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    capture = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=capture * enzyme * donor / (1 * U + donor) * taurine / (1 * U + taurine),
                 per_cycle=[spend(1, enzyme), spend(1, donor), spend(1, taurine), form(1, complexed)])
    finish = cycle(rate=turnover * complexed,
                   per_cycle=[spend(1, complexed), form(1, product), form(1, free), form(1, enzyme)],
                   publish_extent=True)


held = cell.stock(ba.peroxisome, "baat_returning_cholate_taurine", U)
parts: tuple[Component, ...] = (
    ReturningTaurineCapture(enzyme=ba.active, donor=ester, taurine=local, complexed=held,
                            free=ba.free_coa, product=bile),
    Access(pool=ester).named("returning_choloyl_access"),
)
start: dict[Stock, Quantity] = {held: 0 * U}
