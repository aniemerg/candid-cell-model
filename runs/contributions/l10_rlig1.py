"""A conditional ribosomal RNA repair contribution to 60S availability.

Supply otherwise competent 60S particles with a single ligatable
28S discontinuity. Compare unpaired 60S and subsequent small-subunit
joining across RLIG1 abundance. One repair spends one ATP and returns
one AMP and PPi, retaining all RNA within the counted particle.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l05_dtd1 import amp, ppi
from runs.contributions.l05_processome import spare
from runs.contributions.l10_exchange import atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RibosomalRepair(Component):
    source = (
        "Q8N999 PMID 36792600 human 3'-OH and 5'-phosphate ligation, "
        "ATP Km 1.3 micromolar at 37 C, not the GTP value. Use ATP only "
        "at local 100 micromolar/U. doi:10.1093/nar/gkag528 supports "
        "28S integrity and translational homeostasis. Direct access on "
        "a retained particle and sufficiency of one repair for joining "
        "are conditional hypotheses. Assume dilute clients and one "
        "productive repair per T at unit enzyme and saturating ATP."
    )
    enzyme: Stock = reads_amount(U)
    nicked: Stock = reads_amount(U)
    intact: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    repair = cycle(rate=activity * enzyme * nicked * atp / (0.013 * U + atp),
                   per_cycle=[move(1, nicked, intact), move(1, atp, amp), form(1, ppi)],
                   publish_extent=True)


active = cell.stock(cytosol, "active_rlig1", U)
nicked = cell.stock(cytosol, "ligatable_28s_in_60s", U)
reaction = RibosomalRepair(enzyme=active, nicked=nicked, intact=spare,
                           atp=atp_c, amp=amp, ppi=ppi)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(active, 0.025 * U / T, source="Assume 0.25 U active sites as for LSG1."),
    degradation(active, 0.1 / T, source="Borrow illustrative LSG1 lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {active: 0.25 * U, nicked: 0 * U}
