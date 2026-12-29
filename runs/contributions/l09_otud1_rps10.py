"""OTUD1 erases the ZNF598 mark so a stalled ribosome can keep reading.

Q5VV17, PMID 36445135, human cells: OTUD1 associates with ribosomal
subunits and ZNF598. Its catalytic activity opposes ZNF598-dependent RPS10
ubiquitination, suppresses poly(A) stalling and favors polysomes.

l09_znf598 marks a stalled 80S and l06_splitting takes the marked one
apart. Add the reverse step and an alternative end for unmarked stalls,
slow read-through that frees the ribosome with a finished chain. Active
cytosolic OTUD1 therefore moves ribosomes away from RQT splitting and the
RQC slots. It also lengthens the time that GCN1 sees a stall in l12_gcn1.
The nuclear OTUD1 pulse on YAP1 in l09_otud1 stays a separate stock.

Stalls are absent by default. Turn on the hazard in l06_rqc and compare
free ribosomes, occupied RQC slots and eIF2 phosphorylation with OTUD1
supply on and off. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions import translation as tr
from runs.contributions.l06_splitting import stalled, tagged
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CollisionEditing(Component):
    source = (
        "PMID 36445135 for direction, no rate. l09_znf598 lets one marked "
        "state stand for all marks and calls the uS10 chain the one read by "
        "RQT. The paper measured RPS10 (eS10). Assume both go together "
        "when OTUD1 acts. Borrow 1/(U T) from other deubiquitinases, a "
        "third of dilute marking at 1 U ZNF598. Ubiquitin stays buffered "
        "as in l06_splitting. OTUD3 and USP21 are in l09_otud3_rps10. "
        "USP10 is not added."
    )
    enzyme: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    unmarked: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    erase = flow(source=marked, target=unmarked, rate=activity * enzyme * marked,
                 publish_total=True)


class ReadThrough(Component):
    source = (
        "PMIDs 28065601 and 28132843, human reporter cells: less ZNF598 "
        "allows more read-through of poly(A). Assume 0.3/T, a tenth of "
        "dilute marking. The stalled pool mixes ACTB and ALDH2 "
        "diversions, so count the finished chains apart from both proteins."
    )
    unmarked: Stock = reads_amount(U)
    ribosome: Stock = reads_amount(U)
    chains: Stock = reads_amount(U)
    resumption = parameter(0.3 / T, nonnegative=True)
    finish = cycle(rate=resumption * unmarked,
                   per_cycle=[move(1, unmarked, ribosome), form(1, chains)], publish_extent=True)


enzyme = cell.stock(cytosol, "cytosolic_active_otud1", U)
chains = cell.stock(cytosol, "read_through_chains", U)
parts: tuple[Component, ...] = (
    CollisionEditing(enzyme=enzyme, marked=tagged, unmarked=stalled).named("l09_otud1_mark_erasure"),
    ReadThrough(unmarked=stalled, ribosome=tr.free, chains=chains).named("l09_stall_read_through"),
    synthesis(enzyme, 0.1 * U / T, source="Assume balanced supply at 1 U."),
    degradation(enzyme, 0.1 / T, source="Borrow the 10 T lifetime of l09_otud1."),
)
start: dict[Stock, Quantity] = {enzyme: 1 * U, chains: 0 * U}
