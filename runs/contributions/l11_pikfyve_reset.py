"""Compare patch conversion and SPG11 capture with and without reset.
Include marked in total kinase and one bound phosphate per marked unit.
FIG4 enters the assembled state with its substrate and the VAC14 pentamer.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_mtmr6 import kinase, bis, patch, phosphate_c, atp_c, adp_c, route
from runs.contributions.l09_fig4 import assembled, fig4, pentamer, switch
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class KinaseReset(Component):
    source = (
        "R-HSA-1675910. PMID 33098764 Fig 6, purified complex and "
        "phosphosite evidence. Approximate inhibitory phosphorylation "
        "by one site with half residual lipid activity based on S2053E, "
        "a mimic rather than measured phosphoprotein activity. Assume "
        "autophosphorylation on exposed kinase at 0.1/(U T), lump FIG4 "
        "dephosphorylation into successful assembly at existing association "
        "scale. Water buffered. Ignore reciprocal effects on FIG4. "
        "Synthesis enters free unmarked stock in l03_mtmr6."
    )
    exposed: Stock = reads_amount(U)
    inhibited: Stock = reads_amount(U)
    phosphatase: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    complex_: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    auto = parameter(0.1 / (U * T), nonnegative=True)
    residual = parameter(0.5, within=(0, 1))
    reset = parameter(1, within=(0, 1))
    mark = cycle(rate=auto * exposed * donor,
                 per_cycle=[move(1, exposed, inhibited), move(1, donor, adp)])
    add = cycle(rate=residual * route.addition * inhibited * mono * donor,
                per_cycle=[move(1, mono, product), move(1, donor, adp)], publish_extent=True)
    recover = cycle(rate=reset * switch.association * inhibited * phosphatase * scaffold,
                    per_cycle=[move(1, inhibited, complex_), spend(1, phosphatase),
                               spend(1, scaffold), form(1, pi)], publish_extent=True)


marked = cell.stock(cytosol, "endosomal_pikfyve_inhibitory_phosphate", U)
control = KinaseReset(exposed=kinase, inhibited=marked, phosphatase=fig4, scaffold=pentamer,
                      complex_=assembled, mono=patch, product=bis, donor=atp_c, adp=adp_c, pi=phosphate_c)
parts: tuple[Component, ...] = (
    control, Access(pool=pentamer).named("vac14_pentamer_access"),
    Access(pool=marked).named("marked_pikfyve_access"),
    degradation(marked, 0.05 / T, source="Match free kinase loss, carrying bound phosphate out."),
)
start: dict[Stock, Quantity] = {marked: 0 * U}
