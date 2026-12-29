"""Resolve the order behind the net dermatan conversion RHEA:21084.

Q9UL01 and PMC9957132. Use unmodified chondroitin repeats before
GalNAc 4-O-sulfation. DSE interconverts glucuronate and iduronate.
CHST14 sulfates adjacent GalNAc, removing that repeat from reversal.
Select l01_chst7 sites with a suitable neighboring GlcA. Resolve only
the first modification window, without excluding later 6-O-sulfation.
Sum chondroitin, 6S, iduronate and dermatan 4S for repeat recovery.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share
from runs.contributions.l01_chst7 import sites
from runs.contributions.l02_gal3st1 import Sulfation, pap, paps
from runs.contributions.l03_dystroglycan import golgi_stock
from runs.protein_turnover import degradation, synthesis


class DermatanEpimerization(Component):
    source = (
        "PMID 7092807 reports chondroitin Km 0.12 mM. Use a common "
        "1 U half scale for accessible repeat equivalents. No polymer "
        "concentration conversion. Assume equal forward and reverse "
        "activity at equal amounts and match CHST7 at unit input."
    )
    enzyme: Stock = reads_amount(U)
    glucuronate: Stock = reads_amount(U)
    iduronate: Stock = reads_amount(U)
    half = parameter(1 * U, within=(0.001, 1000))
    turnover = parameter(2 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    direct = share(glucuronate, capacity=limit * glucuronate, grant=proportional)
    reverse = share(iduronate, capacity=limit * iduronate, grant=proportional)
    _scale = turnover * enzyme / (half + glucuronate + iduronate)
    convert = flow(source=glucuronate, target=iduronate, rate=_scale * glucuronate, publish_total=True)
    restore = flow(source=iduronate, target=glucuronate, rate=_scale * iduronate, publish_total=True)


active = golgi_stock("active_dse")
chst14 = golgi_stock("active_chst14")
ido = golgi_stock("unsulfated_idoa_galnac")
product = golgi_stock("dermatan_galnac4s")
parts: tuple[Component, ...] = (
    DermatanEpimerization(enzyme=active, glucuronate=sites, iduronate=ido),
    Sulfation(active=chst14, donor=paps, spent=pap, acceptor=ido, product=product).named("chst14"),
    *(part for enzyme in (active, chst14) for part in (
        synthesis(enzyme, 0.05 * U / T, source="Assume unit steady Golgi abundance."),
        degradation(enzyme, 0.05 / T, source="Borrow CHST7 20 T residence."),
    )),
)
start: dict[Stock, Quantity] = {active: 1 * U, chst14: 1 * U, ido: 0 * U, product: 0 * U}
