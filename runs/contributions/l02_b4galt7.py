"""Q9UBV7 RHEA:15297 PMID 24052259. First galactose on Xyl-Ser.

PMC4226115 supports FAM20B phosphorylation of Gal-Xyl and enhanced
GalT-II transfer. Follow the phosphorylation-assisted route only.
The existing l02_fam20b route can still act on preformed unmodified
trisaccharide. New product enters PXYLP1 processing directly. Each
new trisaccharide accounts for two UDP-Gal and one ATP spent upstream.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l02_fam20b import active as kinase
from runs.contributions.l02_pxylp1 import phosphorylated
from runs.contributions.l03_dystroglycan import golgi_stock, udp
from runs.contributions.l11_fam20c import adp, atp
from runs.contributions.l12_lactose import gal
from runs.protein_turnover import degradation, synthesis


class LinkerGalactose(Component):
    source = (
        "Assume Mn availability. Borrow Golgi 1/(U² T) dilute transfer "
        "from B4GALT1 for both linkage-specific additions. Match "
        "FAM20B ATP half scale and kinase rate at the trisaccharide stage."
    )
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    xyl: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    triple: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    activity = parameter(2 / (U * T), nonnegative=True)
    prime = cycle(rate=transfer * first * donor * xyl,
                  per_cycle=[move(1, xyl, pair), move(1, donor, released)], publish_extent=True)
    mark = cycle(rate=activity * kinase * pair * atp / (atp + 1 * U),
                 per_cycle=[move(1, pair, marked), move(1, atp, adp)], publish_extent=True)
    extend = cycle(rate=transfer * second * donor * marked,
                   per_cycle=[move(1, marked, triple), move(1, donor, released)], publish_extent=True)


first = golgi_stock("active_b4galt7")
second = golgi_stock("active_b3galt6")
xyl = golgi_stock("xyl_ser_protein")
pair = golgi_stock("gal_xyl_protein")
marked = golgi_stock("gal_xyl2p_protein")
parts: tuple[Component, ...] = (
    LinkerGalactose(first=first, second=second, kinase=kinase, donor=gal, released=udp,
                    atp=atp, adp=adp, xyl=xyl, pair=pair, marked=marked, triple=phosphorylated),
    *(part for enzyme in (first, second) for part in (
        synthesis(enzyme, 0.1 * U / T, source="Match B3GAT3 1 U abundance."),
        degradation(enzyme, 0.1 / T, source="Borrow B3GAT3 mean 10 T lifetime."),
    )),
)
start: dict[Stock, Quantity] = {
    first: 1 * U, second: 1 * U, xyl: 0 * U, pair: 0 * U, marked: 0 * U,
}
