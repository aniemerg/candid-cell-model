"""PI(3,5)P2-dependent MTM1 recruitment on late endosomes.

At matched PI3P input vary PIKfyve and follow MTM1 activity and SPG11
capture. Both reactions remove only the 3-phosphate. Count one lipid
in each free derivative and include SPG11-occupied sites separately.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l03_mtmr6 import bis, five, plain
from runs.contributions.l09_spg11 import patch
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Myotubularin(Component):
    source = (
        "Q13496 RHEA:12316. PMID 14722070 supports GRAM-domain "
        "PI(3,5)P2 recognition and late endosome function. Borrow apparent "
        "Km ratio 39:17 micromolar for PI3P versus PI(3,5)P2. Set the "
        "latter midpoint to 1 U without assuming bulk lipid concentration. "
        "Assume rapid dilute recruitment with 0.25 U midpoint independent "
        "of catalysis, negligible regulatory occupancy, and 1/T shared "
        "turnover. Buffer water. Follow only recruitment-dependent flux."
    )
    enzyme: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    bis: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    five: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _bound = enzyme * bis / (0.25 * U + bis)
    _rate = turnover * _bound / (1 * U + (17 / 39) * mono + bis)
    direct = cycle(rate=_rate * (17 / 39) * mono,
                   per_cycle=[move(1, mono, plain), form(1, pi)], publish_extent=True)
    convert = cycle(rate=_rate * bis,
                    per_cycle=[move(1, bis, five), form(1, pi)], publish_extent=True)


active = cell.stock(cytosol, "recruitable_active_mtm1", U)
reaction = Myotubularin(enzyme=active, mono=patch, bis=bis, pi=phosphate_c, five=five, plain=plain)
parts: tuple[Component, ...] = (
    reaction,
    # Free enzyme is drawn by its loss, by l11_mtmr12 pairing and by the l11_mtm1_hold
    # kinase complex. One policy here, 2/T proportional access, so the class can be
    # instantiated for a second membrane without publishing another.
    Access(pool=active).named("free_mtm1_access"),
    synthesis(active, 0.05 * U / T, source="Assume sustained unit recruitable cohort."),
    degradation(active, 0.05 / T, source="Borrow l03_mtmr6 illustrative 20 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U}
