"""Human-GEM MAR12036. O96024 B3GALT4 supplies GM1 from Golgi
GM2. PMID 10942779 shows GM2A or saposin B facilitates membrane
GM1 cleavage by acid beta-galactosidase. Choose GM2A as carrier,
GLB1 as hydrolase, with sufficient anionic lipid and buffered water.
Use the existing GALC galactose export and HexA product routes.
Compare direct GM2 trafficking and GalNAc recovery against the
indirect path at matched initial GM3 and UDP-Gal availability.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_gm2a import carrier, gm2
from runs.contributions.l05_b3galt4 import active, gal, udp, golgi_stock
from runs.contributions.l09_gla import glb1, lysosome, sugar
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_b4galnt1 import GangliosideTransfer, product
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Gm1Supply(GangliosideTransfer):
    source = (
        "Borrow GM2 delivery law with 1 U GM2 midpoint, 1/T "
        "saturating turnover at unit UDP-Gal, 2 T per transit. "
        "Return one UDP for each terminal galactose added."
    )


class Gm1Removal(Component):
    source = (
        "Borrow GM2A capture 1/(U T) and GLB1 turnover 1/T at "
        "saturation, assuming half response at 0.5 U carrier-bound "
        "lipid. Return one carrier per cut and retain membrane GM2."
    )
    lipid: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    residual: Stock = reads_amount(U)
    galactose: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    activity = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=capture * lipid * carrier,
                 per_cycle=[move(1, lipid, bound), spend(1, carrier)])
    cut = cycle(rate=activity * enzyme * bound / (0.5 * U + bound),
                per_cycle=[move(1, bound, residual), form(1, carrier), form(1, galactose)],
                publish_extent=True)


golgi = golgi_stock("gm1")
surface = cell.stock(cytosol, "surface_gm1", U)
lumen = cell.stock(lysosome, "membrane_gm1", U)
bound = cell.stock(lysosome, "gm2a_with_gm1", U)
parts: tuple[Component, ...] = (
    Access(pool=product).named("golgi_gm2_access"),
    Gm1Supply(enzyme=active, donor=gal, precursor=product, released=udp, product=golgi,
              surface=surface, lysosomal=lumen),
    Gm1Removal(lipid=lumen, carrier=carrier, bound=bound, enzyme=glb1, residual=gm2, galactose=sugar),
)
# Each state contains one ganglioside backbone and one extra galactose over GM2.
start: dict[Stock, Quantity] = {s: 0 * U for s in (golgi, surface, lumen, bound)}
