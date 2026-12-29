"""An alternative commitment route for free nuclear p53 sets.

Q13356. PMID 11435423 supports U-box ligase activity. PMC12208539
Fig 2 reports interaction in primary mouse erythroid cells and
supports p53 polyubiquitination and loss. Assume this route is
available in a human nuclear pulse of competent PPIL2. No upstream
expression signal or basal coexpression assumed.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l07_jup import p53
from runs.contributions.l09_rnf38 import P53Recognition
from runs.contributions.l09_spop import nuclear_donor
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_ube4b import tagged
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class PPIL2Recognition(P53Recognition):
    source = (
        "Borrow RNF38 reversible capture and effective package transfer "
        "scales. Count a complete tag per donor package. Assume sufficient "
        "commitment to join the UBE4B delivery pool without MDM2 priming."
    )


active = cell.stock(nucleus, "competent_ppil2", U)
bound = cell.stock(nucleus, "ppil2_bound_p53", U)
recognition = PPIL2Recognition(ligase=active, client=p53, bound=bound, package=nuclear_donor,
                               tagged=tagged)
parts: tuple[Component, ...] = (
    recognition, Access(pool=active).named("ppil2_access"),
    Access(pool=bound).named("ppil2_p53_access"),
    synthesis(active, 0 * U / T, source="Optional initial nuclear cohort only."),
    degradation(active, 0.1 / T, source="Borrow 10 T unbound RNF38 lifetime."),
)
# Compare MDM2-bound sets at equal p53 input. Include bound in PPIL2
# and p53 totals. Tagged clients lose pathway identity at convergence.
start: dict[Stock, Quantity] = {active: 0 * U, bound: 0 * U}
