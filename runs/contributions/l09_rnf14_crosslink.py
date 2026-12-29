"""GP-Q9UBS8-0085020. RNF14 puts K6 chains on proteins crosslinked to mRNA.

The annotation cites PMID 27863242, a paper on ribosome structures whose
abstract does not mention RNF14, so other sources are used. PMID 37951216
(Zhao et al. 2023, human cells, read at PMC10783637): ribosomes that run
into an mRNA-crosslinked protein trigger K6- and K48-linked chains on it.
RNF14 is required, RNF25 and GCN1 help but can be missed, and the
proteasome removes the adduct. SND1 and HDLBP adducts need this route.
YBX1 and YBX3 adducts fall without ubiquitin and are left out. PMID 37951215 (2023, abstract
read): endogenous formaldehyde makes such crosslinks, and VCP resolves
them after RNF14 marks them.

l06_rnf14 spends the same RNF14 on eEF1A trapped in the ribosome. Here a
translating ACTB ribosome stops at a crosslink, RNF14 tags the adduct,
the l09_vcp motor clears it from the mRNA with ATP, the ribosome resumes
in its original pool and the shared proteasome digests the adduct. Each
stop holds one ribosome, so slow tagging lowers ACTB output and free
ribosomes. Add crosslinks and compare ACTB completion with RNF14 at 0
and 1 U, then with RNF25 removed.

Count an adduct as free on mRNA, at a ribosome, tagged, released, in the
proteasome or digested, and each ribosome once. Formaldehyde stocks sit
in the nucleus and matrix only, so crosslinks enter as an optional pulse
and the default cell is unchanged. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.contributions.l06_rnf14 import active as rnf14
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_rnf25 import active as rnf25
from runs.contributions.l09_turnover import Process, free as proteasome
from runs.contributions.l09_vcp import motor
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_gcn1 import gcn1
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis


class CrosslinkResolution(Component):
    source = (
        "PMIDs 37951216 and 37951215 for order and enzymes, no rate read. "
        "Assume 1/(U T) ribosome encounter, the 1/(U U T) RNF14 transfer of "
        "l06_rnf14 with one precharged package for the mixed K6 and K48 "
        "chains, and the 1/(U U T) VCP step of l09_vcp with one "
        "representative ATP. RNF25 and GCN1 raise tagging from an assumed "
        "0.25 floor with 0.1 U half responses, because their knockouts "
        "stabilized SND1 adducts less than the RNF14 knockout. GCN1 is "
        "read, not held. The stopped ribosome keeps its chain and mRNA. "
        "Collision with a trailing ribosome is not resolved."
    )
    engaged: Stock = reads_amount(U)
    crosslink: Stock = reads_amount(U)
    stopped: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    helper: Stock = reads_amount(U)
    sensor: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    adduct: Stock = reads_amount(U)
    encounter = parameter(1 / (U * T), nonnegative=True)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    unfolding = parameter(1 / (U * U * T), nonnegative=True)
    floor = parameter(0.25, within=(0, 1))
    half = parameter(0.1 * U, within=(0.001, 1000))
    _support = floor + (1 - floor) * helper / (half + helper) * sensor / (half + sensor)
    stop = cycle(rate=encounter * engaged * crosslink,
                 per_cycle=[move(1, engaged, stopped), spend(1, crosslink)], publish_extent=True)
    tag = cycle(rate=transfer * ligase * donor * stopped * _support,
                per_cycle=[move(1, stopped, tagged), spend(1, donor)], publish_extent=True)
    clear = cycle(rate=unfolding * motor * tagged * atp,
                  per_cycle=[move(1, tagged, engaged), form(1, adduct), move(1, atp, adp), form(1, pi)],
                  publish_extent=True)


crosslink, stopped, tagged, adduct, busy, products = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "mrna_protein_crosslinks", "actb_ribosome_at_crosslink", "k6_k48_tagged_crosslink_ribosome",
        "released_ub_crosslink_adduct", "proteasome_crosslink_adduct", "crosslink_adduct_peptide_units",
    )
)
parts: tuple[Component, ...] = (
    CrosslinkResolution(engaged=tr.actb_engaged, crosslink=crosslink, stopped=stopped, ligase=rnf14,
                        helper=rnf25, sensor=gcn1, donor=donor, tagged=tagged, motor=motor, atp=atp_c,
                        adp=adp_c, pi=phosphate_c, adduct=adduct).named("l09_rnf14_crosslink_resolution"),
    Delivery(extracted=adduct, available=proteasome, occupied=busy).named("l09_deliver_crosslink_adduct"),
    Process(bound=busy, free=proteasome, products=products).named("l09_process_crosslink_adduct"),
    synthesis(crosslink, 0 * U / T, source="Optional formation of the RNF14-dependent, SND1-like subset."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
