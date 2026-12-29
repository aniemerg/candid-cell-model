"""Release polyadenylated cap reporters at the cytoplasmic pore face.

Q9UMR2 GO:0016973 and GO:0016887. Human export machinery structures
and biochemical experiments (PMID 29899397) support DDX19 activation
at the cytoplasmic pore for export-factor removal. Count competent
DDX19B with Gle1, NUP42 and NUP214 permissive. Assume each cap reporter
arrives polyadenylated and carrier-bound. One ATP to ADP per successful
release is an effective minimum. Phosphate, repeated cycles and turnover
of the untracked carrier are implicit. Use the same ATP-dependent delay
for both cap states, before ATXN2L retention and ribosome loading.

Shared saturable enzyme access with 1 U half-saturation for combined RNA.
At unit ATP and enzyme and low cargo, assume 1 T mean residence like the
preceding transport step. No conversion to physical time or concentration.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l04_pcif1 as caps, l10_exchange as energy
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TerminalExport(Component):
    source = "Q9UMR2. Both pore cohorts draw on the same active DDX19B."
    enzyme: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    other: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    remodel = cycle(
        rate=activity * enzyme * atp * cargo / (cargo + other + 1 * U),
        per_cycle=[spend(1, cargo), spend(1, atp), form(1, adp), form(1, released)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_pore_ddx19b", U)
plain = TerminalExport(
    enzyme=active, cargo=caps.plain_pore, other=caps.marked_pore, released=caps.plain,
    atp=energy.atp_c, adp=energy.adp_c,
).named("ddx19b_am")
marked = TerminalExport(
    enzyme=active, cargo=caps.marked_pore, other=caps.plain_pore, released=caps.marked,
    atp=energy.atp_c, adp=energy.adp_c,
).named("ddx19b_m6am")
parts: tuple[Component, ...] = (
    plain, marked,
    synthesis(active, 0.1 * U / T, source="Effective DDX19B production and pore recruitment."),
    degradation(active, 0.1 / T, source="Assume a mean active lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U}
