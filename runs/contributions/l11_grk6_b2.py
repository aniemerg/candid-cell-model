"""Compare IP3 delivery to ITPKA after a fixed occupied B2 pulse
with variable GRK6 contribution. Count modified with occupied and
uncoupled B2 and retain the ligand equivalent through all three.
Each cluster holds two phosphates until clearance.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share
from runs.contributions.l05_bdkrb2 import occupied, inactive
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_grk6 import kinase
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class B2Cluster(Component):
    source = (
        "OmniPath P43250-P30411 PMID 11517230. Human B2 receptor "
        "phosphopeptide distribution and clustered phosphorylation "
        "linked to PLC desensitization. Treat GRK6 as an effective "
        "contributor in cells, without assigning direct catalysis "
        "at particular sites or an obligatory complex. Assume rapid "
        "completion of two transfers, suppressing PLC while marked. "
        "Borrow half the single-mark ADRB2 rate for two marks, "
        "2 T pooled phosphatase delay and 1/T access covering two "
        "basal uncoupling hazards. Treat existing uncoupling as "
        "independent background. Buffer water."
    )
    enzyme: Stock = reads_amount(U)
    coupled: Stock = reads_amount(U)
    desensitized: Stock = reads_amount(U)
    uncoupled: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    limit = parameter(1 / T, nonnegative=True)
    access = share(coupled, capacity=limit * coupled, grant=proportional)
    activity = parameter(0.25 / (U * U * T), nonnegative=True)
    clearance = parameter(0.5 / T, nonnegative=True)
    mark = cycle(rate=activity * enzyme * coupled * atp,
                 per_cycle=[move(1, coupled, desensitized), move(2, atp, adp)], publish_extent=True)
    reset = cycle(rate=clearance * desensitized,
                  per_cycle=[move(1, desensitized, uncoupled), form(2, pi)])


marked = cell.stock(cytosol, "bdkrb2_clustered_phosphates", U)
parts: tuple[Component, ...] = (
    B2Cluster(enzyme=kinase, coupled=occupied, desensitized=marked,
              uncoupled=inactive, atp=atp_c, adp=adp_c, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {marked: 0 * U}
