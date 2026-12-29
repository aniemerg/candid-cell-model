"""R-HSA-975829 and PMC5939069, human MGAT2 acceptor complex.

Follow the structural assignment rather than the event title.
GlcNAc on the alpha1,3 arm licenses addition of beta1,2 GlcNAc
to the alpha1,6 arm after MAN2A1 has removed two mannoses.
Follow a Golgi cohort without prior core fucose. Hold Zn, Mn,
water and pH permissive. Combine both hydrolyses per completion.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l02_fut8 import g0
from runs.contributions.l02_mgat4b import GnTIVb
from runs.contributions.l03_dystroglycan import golgi_stock, udp
from runs.contributions.l11_slc35a5 import lumen
from runs.protein_turnover import degradation, synthesis


class MedialMannosidase(Component):
    source = "Use GnT-V illustrative unit acceptor midpoint and one completed glycan per enzyme per T."
    enzyme: Stock = reads_amount(U)
    five: Stock = reads_amount(U)
    three: Stock = reads_amount(U)
    mannose: Stock = reads_amount(U)
    half = parameter(1 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    trim = cycle(rate=turnover * enzyme * five / (half + five),
                 per_cycle=[move(1, five, three), form(2, mannose)], publish_extent=True)


class GnTII(GnTIVb):
    source = (
        "Use GnT-IVb 0.242 mM donor midpoint at 1 mM/U as a proxy "
        "and GnT-V 1 U acceptor scale. Independent saturation and "
        "1/T turnover assumed. No MGAT2 affinity inferred from structure."
    )


five = golgi_stock("glcnac_man5_glcnac2")
three = golgi_stock("glcnac_man3_glcnac2")
mannose = golgi_stock("mannose")
hydrolase = golgi_stock("active_man2a1")
active = golgi_stock("active_mgat2")
parts: tuple[Component, ...] = (
    MedialMannosidase(enzyme=hydrolase, five=five, three=three, mannose=mannose),
    GnTII(active=active, donor=lumen, substrate=three, product=g0, released=udp, ks=1 * U),
    *(part for protein in (hydrolase, active) for part in (
        synthesis(protein, 0.05 * U / T, source="Balance unit Golgi enzyme as for FUT8."),
        degradation(protein, 0.05 / T, source="Borrow FUT8 20 T lifetime."),
    )),
)
# Compare a 1 U MGAT1 product pulse against withheld input for FUT8
# and branching. Two free mannoses per new three or downstream G0.
start: dict[Stock, Quantity] = {
    five: 0 * U, three: 0 * U, mannose: 0 * U, hydrolase: 1 * U, active: 1 * U,
}
