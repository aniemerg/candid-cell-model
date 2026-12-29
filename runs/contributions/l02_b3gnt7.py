"""Extend a sulfated keratan chain by one repeat in a corneal context.

Q8NFL0, PMIDs 14706853 and 17690104. L2L2 and L2L4 share the
terminal galactose but differ by internal galactose sulfation. Pool
the resulting ends after GlcNAc addition. Follow the CHST6-assisted
route through B4GALT4 with one new sulfate per completed repeat.
Omit unsulfated elongation and further rounds.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l02_b4galt3 import b4galt4
from runs.contributions.l02_gal3st1 import Sulfation, pap, paps
from runs.contributions.l03_dystroglycan import golgi_stock, udp
from runs.contributions.l11_slc35a5 import lumen
from runs.contributions.l12_lactose import GalTransfer, gal
from runs.protein_turnover import degradation, synthesis


class KeratanExtension(Component):
    source = (
        "Q8NFL0 Km L2L2 0.36 mM and L2L4 0.10 mM. Assume 0.1 mM/U "
        "for each glycan, competition at one active site, equal "
        "saturating rates and linear donor dependence. Use illustrative "
        "1/T turnover at unit donor as for other Golgi transfers."
    )
    active: Stock = reads_amount(U)
    l2l2: Stock = reads_amount(U)
    l2l4: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    added: Stock = reads_amount(U)
    km22 = parameter(3.6 * U, within=(0.001, 1000))
    km24 = parameter(1 * U, within=(0.001, 1000))
    activity = parameter(1 / (U * T), nonnegative=True)
    _flux = activity * active * donor / (1 + l2l2 / km22 + l2l4 / km24)
    first = cycle(rate=_flux * l2l2 / km22,
                  per_cycle=[move(1, l2l2, added), move(1, donor, released)], publish_extent=True)
    second = cycle(rate=_flux * l2l4 / km24,
                   per_cycle=[move(1, l2l4, added), move(1, donor, released)], publish_extent=True)


class KeratanSulfation(Sulfation):
    source = "PMID 17690104. CHST6 transfer at the GAL3ST1 unit rate with shared Golgi PAPS."


active = golgi_stock("active_b3gnt7")
chst6 = golgi_stock("active_chst6")
l2l2 = golgi_stock("keratan_l2l2")
l2l4 = golgi_stock("keratan_l2l4")
added = golgi_stock("keratan_added_glcnac")
sulfated = golgi_stock("keratan_added_glcnac6s")
extended = golgi_stock("keratan_extended")
route = KeratanExtension(active=active, l2l2=l2l2, l2l4=l2l4, donor=lumen, released=udp, added=added)
sulfation = KeratanSulfation(active=chst6, donor=paps, spent=pap, acceptor=added, product=sulfated)
finish = GalTransfer(active=b4galt4, donor=gal, acceptor=sulfated, product=extended,
                     released=udp).named("keratan_b4galt4")
parts: tuple[Component, ...] = (
    route, sulfation, finish,
    *(part for enzyme in (active, chst6) for part in (
        synthesis(enzyme, 0.05 * U / T, source="Assume steady Golgi maturation at 1 U."),
        degradation(enzyme, 0.05 / T, source="Match B4GALT4 20 T lifetime."),
    )),
)
# Swap equal glycan inputs with matched donors and compare residual PAPS
# available to GAL3ST1. Five end states conserve chains. Only sulfated
# and extended carry new sulfate. Starting sulfates remain on every chain.
start: dict[Stock, Quantity] = {
    active: 1 * U, chst6: 1 * U, l2l2: 0 * U, l2l4: 0 * U,
    added: 0 * U, sulfated: 0 * U, extended: 0 * U,
}
