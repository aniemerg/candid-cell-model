"""OS-9 holds misfolded clients without glycans, and they go on without it.

Q13438, PMID 19084021 (Bernasconi et al. 2008, J Mol Biol; human cells with
RNA interference): OS-9 is raised by ER stress, binds ERAD components and
substrates, and is required for efficient ubiquitination of glycosylated
clients, yet it also binds a misfolded nonglycosylated protein destined for
ERAD, while that protein's ubiquitination and degradation do not need OS-9.
The authors propose recognition by polypeptide rather than glycan signals,
with the transfer step required only for glycan-bearing clients. The GO row
gives ubiquitin-dependent protein catabolic process from that study.

l02_os9 lets the OS-9 and XTP3B site pools carry trimmed glycoprotein clients
to HRD1 and says nothing about nonglycosylated ones. Add that cohort: it binds
an OS-9 site reversibly and leaves again unchanged, so while bound the site
cannot deliver a glycoprotein, and the free form reaches the HRD1 clients of
l09_erad by a lumped route that needs no lectin.

So OS-9 sites become a limiting resource two client classes compete for, and a
nonglycosylated pulse slows glycoprotein delivery while still feeding the same
dislocation and proteasome machinery. The cohort is optional and starts at
zero, so the default cell is unchanged.

Compare delivered glycoprotein clients across nonglycosylated pulses at equal
OS-9 and XTP3B sites. The ER stress upregulation of OS-9 in the same paper is
not modeled: the site pools have no transcriptional input here, which is a gap
rather than a claim of constancy. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l02_os9 import GlycanAccess, os9
from runs.contributions.l09_erad import presented
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis


class PolypeptideBinding(Component):
    source = (
        "PMID 19084021 for the binding, its independence from the glycan and "
        "the OS-9-independent fate. No rate or affinity is reported. Borrow "
        "the 1/(U T) capture of l02_os9 so the two client classes compete on "
        "equal terms at equal abundance, which the paper does not measure, "
        "and assume a 2 T residence, twice the delivery delay there, so a "
        "bound site is held for longer than a productive one. Assume the "
        "lumped OS-9-independent delivery takes the same 1 T as the lectin "
        "route; the paper shows that it happens, not how fast. As in "
        "l02_os9 and l09_erad, cytosol indexes the luminal face."
    )
    client: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    target: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    delivery = parameter(1 / T, nonnegative=True)
    capture = cycle(rate=association * client * free,
                    per_cycle=[move(1, client, bound), spend(1, free)], publish_extent=True)
    let_go = cycle(rate=escape * bound,
                   per_cycle=[move(1, bound, client), form(1, free)])
    deliver = flow(source=client, target=target, rate=delivery * client, publish_total=True)


client, bound = (
    cell.stock(cytosol, name, U)
    for name in ("er_nonglycosylated_misfolded_clients", "er_os9_nonglycan_client")
)
# The OS-9 sites keep their declaration, starting amount and policy in l02_os9.
parts: tuple[Component, ...] = (
    PolypeptideBinding(client=client, free=os9, bound=bound,
                       target=presented).named("l09_os9_holds_nonglycan_client"),
    GlycanAccess(client=client).named("l09_nonglycan_client_access"),
    GlycanAccess(client=bound).named("l09_os9_nonglycan_client_access"),
    synthesis(client, 0 * U / T, source="Optional misfolded nonglycosylated cohort."),
)
# Each bound unit counts one client and one OS-9 site. The client stays
# counted after delivery as an HRD1-presented client in l09_erad.
start: dict[Stock, Quantity] = {client: 0 * U, bound: 0 * U}
