"""OmniPath P24385/P17480. PMID 10202152 reports direct UBF
phosphorylation by cyclin D1-CDK4 at Ser484 in a study of G1
activation in mouse fibroblasts. Transfer the mechanism to a human
G1 scenario provisionally. CDK4 supplies catalysis. Use assembled
active kinase, distinct from cyclin already marked for AMBRA1.

Reassign a subset of sl1_ready to pending, with one UBTF1 per site.
Assume phosphorylation sufficient to restore competence in this
otherwise prepared subset. Once accessible, the mark stays with
the promoter through Pol I engagement and recycling. Count marked
sites by extent. Assume rapid nuclear ATP exchange and 1/T transfer
at unit partners. Ignore bound UBTF replacement on this pulse.
Nondividing hepatocyte half-lives do not calibrate this G1 state."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis
from cellmodel import move
from runs.contributions.l07_sl1 import sl1_ready
from runs.contributions.l10_exchange import atp_c, adp_c


class G1TemplateActivation(Component):
    source = __doc__
    active: Stock = reads_amount(U)
    pending: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    activate = cycle(rate=activity * active * pending * atp,
                     per_cycle=[move(1, pending, ready), move(1, atp, adp)],
                     publish_extent=True)


active = cell.stock(nucleus, "active_cyclin_d1_cdk4", U)
pending = cell.stock(nucleus, "sl1_ubtf_pending", U)
reaction = G1TemplateActivation(
    active=active,
    pending=pending,
    ready=sl1_ready,
    atp=atp_c,
    adp=adp_c,
)
parts: tuple[Component, ...] = (reaction, *(
    process for enzyme in (active,) for process in (
        synthesis(enzyme, 0 * U / T, source="No sustained supply in the conditional pulse."),
        degradation(enzyme, 0.1 / T, source="Assume slow loss with 10 T mean lifetime."),
    )
))
start: dict[Stock, Quantity] = {
    active: 0 * U,
    pending: 0 * U,
}
