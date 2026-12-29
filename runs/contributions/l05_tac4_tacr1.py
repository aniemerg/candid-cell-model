"""Q86UU9 TAC4. Outside endokinin occupies NK1 receptor and draws on
shared resting Gq.

PMID 12716968 (Page et al., PNAS 2003; human receptor assays and
hemodynamics): the TAC4 products endokinin A and B act at the NK1
(substance P) receptor with potency like substance P, while endokinin
C and D are weak. UniProt lists the products as secreted, so the
peptide arrives from outside as a pulse and this cell does not make
it. Pool the NK1-active products and leave the weak ones out. TACR1
had no stock, so the receptor cohort is declared here and is off by
default. Other users import it from this file.

Recruited partner: Gq-GDP from the single resting pool of l09_mrgprx4,
shared with NKA on TACR2, NKB on TACR3 and other Gq receptors. Second
step: exchange returns Gq-GTP to the existing PLC route. Compare
resting Gq left for an equal NKB pulse, and PLC extent, with and
without endokinin in an NK1-positive cohort. Count the ternary toward
peptide, receptor and Gq totals, and its GDP toward guanine.

Borrowed or assumed: the encounter scheme and every rate are the
TACR3 model scales, no measured kinetics. Weaker action at NK2 and
NK3, Gs coupling, arrestin and internalization, and the sperm
motility context of PMID 17437961 are not modeled. Illustrative, not
a prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_tacr3 import NeurokininBCapture
from runs.contributions.l09_mrgprx4 import active, resting
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gdp, gtp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class EndokininCapture(NeurokininBCapture):
    source = (
        "PMID 12716968 NK1 agonism by endokinin A and B. Gq coupling of "
        "NK1 is the receptor's established route. Borrow the TACR3 "
        "GDP-retaining encounter, 1/(U T) association, 1/T release and "
        "exchange matching association at unit GTP."
    )


# Index the outside peptide at the cytosolic interface as for TACR2.
peptide = cell.stock(cytosol, "outside_endokinin", U)
surface = cell.stock(cytosol, "surface_tacr1", U)
occupied = cell.stock(cytosol, "endokinin_tacr1", U)
coupled = cell.stock(cytosol, "endokinin_tacr1_gnaq_gdp", U)
parts: tuple[Component, ...] = (
    EndokininCapture(ligand=peptide, receptor=surface, bound=occupied, ternary=coupled,
                     inactive=resting, engaged=active, donor=gtp,
                     displaced=gdp).named("l05_endokinin_tacr1_capture"),
    # Peptide binding and first-order loss both draw on free receptor.
    Access(pool=surface).named("l05_surface_tacr1_access"),
    synthesis(surface, 0 * U / T, source=(
        "Assumed. No Translation exists. Off outside a supplied "
        "NK1-positive cohort."
    )),
    degradation(surface, 0.05 / T, source="Assume 20 T free surface lifetime."),
)
start: dict[Stock, Quantity] = {
    peptide: 0 * U, surface: 0 * U, occupied: 0 * U, coupled: 0 * U,
}
