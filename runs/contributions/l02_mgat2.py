"""R-HSA-975829 and PMC5939069, human MGAT2 acceptor complex.

Follow the structural assignment rather than the event title.
GlcNAc on the alpha1,3 arm licenses addition of beta1,2 GlcNAc
to the alpha1,6 arm after MAN2A1 has removed two mannoses.
Follow a Golgi cohort without prior core fucose. Hold Zn, Mn,
water and pH permissive. See R-HSA-975814 for both hydrolases.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l02_man2a import MedialMannosidase, MedialAccess, alternate, bound, other
from runs.contributions.l02_man1b1 import golgi_sugar as mannose
from runs.contributions.l02_mgat1 import primed as five
from runs.contributions.l02_fut8 import g0
from runs.contributions.l02_mgat4b import GnTIVb
from runs.contributions.l03_dystroglycan import golgi_stock, udp
from runs.contributions.l11_slc35a5 import lumen
from runs.protein_turnover import degradation, synthesis


class GnTII(GnTIVb):
    source = (
        "Use GnT-IVb 0.242 mM donor midpoint at 1 mM/U as a proxy "
        "and GnT-V 1 U acceptor scale. Independent saturation and "
        "1/T turnover assumed. No MGAT2 affinity inferred from structure."
    )


three = golgi_stock("glcnac_man3_glcnac2")
hydrolase = golgi_stock("active_man2a1")
active = golgi_stock("active_mgat2")
parts: tuple[Component, ...] = (
    MedialAccess(glycan=five),
    MedialMannosidase(enzyme=hydrolase, five=five, four=bound, three=three, mannose=mannose).named("man2a1_trim"),
    MedialMannosidase(enzyme=alternate, five=five, four=other, three=three, mannose=mannose).named("man2a2_trim"),
    GnTII(active=active, donor=lumen, substrate=three, product=g0, released=udp, ks=1 * U),
    *(part for protein in (hydrolase, active) for part in (
        synthesis(protein, 0.05 * U / T, source="Balance unit Golgi enzyme as for FUT8."),
        degradation(protein, 0.05 / T, source="Borrow FUT8 20 T lifetime."),
    )),
)
# Compare a 1 U MGAT1 product pulse against withheld input for FUT8
# and branching. Two free mannoses per new three or downstream G0.
start: dict[Stock, Quantity] = {
    three: 0 * U, hydrolase: 1 * U, active: 1 * U,
}
