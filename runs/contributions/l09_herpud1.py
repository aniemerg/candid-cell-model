"""Q15011. PMID 24366871 implicates HERP1/2 in DERL2
recruitment to HRD1–SEL1L. Resolve a HERPUD1 subset in the
FAM8A1 arm, without requiring FAM8A1 in all ERAD. Compare
OS9 processing and UBE2G2 demand at fixed ligase. Track HRD1
through channel docking into the existing l09_derl2.held state.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_derl2 import derl2, on_os9, held
from runs.contributions.l09_fam8a1 import fam8, herp, complete
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class HerpDocking(InhibitorBinding):
    source = (
        "Assume one DERL2 site per HERPUD1-containing ligase, "
        "with DERL2 1 T unit capture and 2 T mean residence."
    )


class LectinHandoff(Component):
    source = (
        "Assume recruited DERL2 accepts one OS9 client in 1 T "
        "at unit input. Pool accessory exchange with handoff, "
        "returning HERPUD1 and FAM8A1 before the first transfer. "
        "No extra ubiquitin or second extraction."
    )
    complexed: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    organizer: Stock = reads_amount(U)
    recruiter: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    load = cycle(rate=capture * complexed * client,
                 per_cycle=[move(1, complexed, loaded), spend(1, client),
                            form(1, organizer), form(1, recruiter)], publish_extent=True)


bound = cell.stock(cytosol, "herpud1_fam8a1_hrd1_sel1l_derl2", U)
parts: tuple[Component, ...] = (
    HerpDocking(inhibitor=complete, partner=derl2, bound=bound),
    LectinHandoff(complexed=bound, client=on_os9, loaded=held, organizer=fam8, recruiter=herp),
    Access(pool=complete).named("herpud1_hrd1_access"),
    Access(pool=bound).named("herpud1_derl2_access"),
    Access(pool=herp).named("free_herpud1_access"),
    synthesis(herp, 0 * U / T, source="Retain conditional HERPUD1 pulse."),
    degradation(herp, 0.1 / T, source="Borrow 10 T idle lifetime from DERL2."),
)
start: dict[Stock, Quantity] = {bound: 0 * U}
