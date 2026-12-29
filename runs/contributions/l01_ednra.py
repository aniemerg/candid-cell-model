"""Conditional vascular smooth muscle ET-1 response. Supply extracellular
ET-1 directly or through l11_ece2. Compare equal EDNRA at different
p63RhoGEF supply. Follow l12_rock2 MYPT1 inhibition and light-chain
phosphorylation. Count ET-1 and receptor in both complexes, GDP-Gq
also in the ternary. Each Gq or RhoA exchange releases one GDP.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_tacr3 import NeurokininBCapture
from runs.contributions.l02_arhgap18 import signal
from runs.contributions.l05_ggtase import membrane
from runs.contributions.l09_mrgprx4 import active, resting
from runs.contributions.l10_cyclase import gdp, gtp
from runs.contributions.l11_ece2 import outside
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class EndothelinCapture(NeurokininBCapture):
    source = (
        "P25101, PMID 15475516 and PMC3211138. Select ET-A and Gq "
        "in a responsive cohort. Borrow reversible TACR3 engagement "
        "and exchange at 1 T per step at unit inputs. Omit other "
        "receptor subtypes. Hold surface cohort stable for this pulse."
    )


class P63Exchange(Component):
    source = (
        "PMC3211138, ET-1 response in mouse portal vein. Transfer "
        "Gq-dependent p63RhoGEF activation to human smooth muscle. "
        "Assume rapid association without depleting Gq-GTP and no "
        "basal contribution from this additional GEF. Borrow l09_lpar6 "
        "1 U half-scale and 1/T exchange at saturation and unit partners."
    )
    enzyme: Stock = reads_amount(U)
    gq: Stock = reads_amount(U)
    rho: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    activate = cycle(rate=activity * enzyme * rho * donor * gq / (1 * U + gq),
                     per_cycle=[move(1, rho, signal), move(1, donor, released)], publish_extent=True)


receptor, bound, coupled, enzyme = (
    cell.stock(cytosol, name, U) for name in (
        "surface_ednra", "et1_ednra", "et1_ednra_gnaq_gdp", "competent_p63rhogef",
    )
)
parts: tuple[Component, ...] = (
    EndothelinCapture(ligand=outside, receptor=receptor, bound=bound, ternary=coupled,
                       inactive=resting, engaged=active, donor=gtp, displaced=gdp),
    P63Exchange(enzyme=enzyme, gq=active, rho=membrane, signal=signal, donor=gtp, released=gdp),
    synthesis(enzyme, 0 * U / T, source="Optional ARHGEF25 supply."),
    degradation(enzyme, 0.05 / T, source="Borrow ROCK2 lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (receptor, bound, coupled, enzyme)}
