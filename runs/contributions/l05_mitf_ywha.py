"""R-HSA-9926479. PMID 16822840 tested eta, gamma and zeta
association with MITF. Resolve YWHAH and YWHAG as alternative
homodimer pulses competing with shared YWHAZ for cytosolic pS173
MITF-M. Omit mixed dimers, assume equal binding and one MITF chain
per bound dimer. No transfer of total hepatocyte copies or half-life
to active melanocyte fractions.

At matched MARK3 vary gamma and eta supply. Compare free YWHAZ
and MITF nuclear arrival. Count each occupied dimer as two adapter
chains and one marked MITF. Only exposed marks reset.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l05_mark3_mitf import marked
from runs.contributions.l05_mitf import PmelBinding
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AdapterBinding(PmelBinding):
    source = "Match YWHAZ 1/(U T) association and 0.5/T dissociation at MITF-M."


gamma, eta, bound_g, bound_h = (cell.stock(cytosol, name, U) for name in (
    "ywhag_dimer", "ywhah_dimer", "mitf_m_p173_ywhag", "mitf_m_p173_ywhah",
))
parts: tuple[Component, ...] = tuple(
    rule for dimer, bound, label in ((gamma, bound_g, "ywhag"), (eta, bound_h, "ywhah"))
    for rule in (
        AdapterBinding(factor=marked, vacant=dimer, bound=bound).named("mitf_" + label),
        Access(pool=dimer).named(label + "_access"),
        synthesis(dimer, 0 * U / T, source="Optional input of preassembled pairs."),
        degradation(dimer, 0.05 / T, source="Borrow free MARK3 lifetime of 20 T."),
    )
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (gamma, eta, bound_g, bound_h)}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_ywhah = measured_lifetime("YWHAH", eta)
parts = life_ywhah.renew(parts)
start.update(life_ywhah.start)
