"""TOPORS uses charged UBE2E1 to send p53 to the nuclear proteasome.

P51965 with TOPORS, PMID 15247280 (Rajendra et al. 2004, J Biol Chem, in
vitro reconstitution and a human osteosarcoma line): the TOPORS RING works as
an E3 ubiquitin ligase with UbcH5a, UbcH5c and UbcH6, which is UBE2E1, but
not with UbcH7, CDC34 or UbcH2b, a conserved RING tryptophan is required, and
p53 is a substrate whose level falls in a proteasome-dependent way when TOPORS
is raised. The GO rows carry protein polyubiquitination and ubiquitin
conjugating enzyme activity from that study.

l09_ube2e1 charges nuclear UBE2E1 and spends it on H2AK119 with RNF2, and
l07_topors holds a TOPORS cohort for SUMO1 transfer to SIN3A. l09_rnf38
modifies the free p53 sets of l07_jup but infers no degradation. Add the
ubiquitin branch: TOPORS holds one free p53 set, charged UBE2E1 delivers the
ubiquitin and leaves as the free enzyme, and the tagged set goes to the
nuclear proteasome of l09_spop.

So p53 sets now have a proteasomal fate besides masking by MDM2, and TOPORS
draws on the same charged UBE2E1 that writes H2AK119 and on the same p53
sets that RNF38, JUP recruitment and the SFN promoter use. TOPORS starts at
zero, so the default cell is unchanged. Compare SFN output and H2AK119
marking across TOPORS inputs at equal UBE2E1 supply. Implemented, not
exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l07_jup import p53
from runs.contributions.l07_topors import active
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_spop import nuclear_slots
from runs.contributions.l09_turnover import Access, Process
from runs.contributions.l09_ube2e1 import charged, idle
from runs.nuclear_inventory import cell, nucleus


class ToporsUbiquitination(Component):
    source = (
        "PMID 15247280 for the ligase, the E2 choice, the substrate and the "
        "proteasomal fate. No rate, site or chain length is reported. Borrow "
        "the l09_rnf38 1/(U T) capture of a p53 set and 0.5/T release, and "
        "the 1/(U T) transfer of other nuclear E2 steps, with one charged "
        "UBE2E1 standing for the whole chain. UbcH5a and UbcH5c also work "
        "in vitro; only UBE2E1 has a nuclear stock here. The TOPORS pool is "
        "labelled SUMO-competent in l07_topors and is reused as one protein "
        "cohort, since the same RING carries this activity. Whether a SUMO "
        "transfer and this transfer exclude each other is unknown, not "
        "resolved, so the enzyme is read and retained in both."
    )
    ligase: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    discharged: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    hold = cycle(rate=capture * ligase * client,
                 per_cycle=[move(1, client, bound), spend(1, ligase)], publish_extent=True)
    let_go = cycle(rate=off * bound, per_cycle=[move(1, bound, client), form(1, ligase)])
    tag = cycle(rate=transfer * bound * donor,
                per_cycle=[move(1, bound, tagged), move(1, donor, discharged), form(1, ligase)],
                publish_extent=True)


bound, tagged, occupied, products = states = tuple(
    cell.stock(nucleus, name, U) for name in (
        "topors_p53_sets", "topors_tagged_p53_sets", "proteasome_topors_p53_sets",
        "topors_p53_peptide_equivalents",
    )
)
# TOPORS, UBE2E1, the p53 sets and the nuclear slots keep their declarations,
# starting amounts, policies and turnover with their owners.
parts: tuple[Component, ...] = (
    ToporsUbiquitination(ligase=active, client=p53, bound=bound, donor=charged, discharged=idle,
                         tagged=tagged).named("l09_topors_tags_p53"),
    Delivery(extracted=tagged, available=nuclear_slots,
             occupied=occupied).named("l09_deliver_topors_p53"),
    Process(bound=occupied, free=nuclear_slots, products=products).named("l09_process_topors_p53"),
    *(Access(pool=s).named("l09_" + label + "_access") for s, label in (
        (bound, "topors_p53"), (tagged, "topors_tagged_p53"),
    )),
)
# Each held, tagged or proteasome-bound unit counts one p53 set, with one
# ubiquitin on the tagged and bound states, and each held unit one TOPORS.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
