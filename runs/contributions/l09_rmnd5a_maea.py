"""RMND5A and MAEA complete the CTLH ligase that keeps HBP1 low.

PMID 29911972, human cells and reconstituted complexes: MAEA and RMND5A
are both required for catalysis with UBE2H, and HBP1 accumulates without
the ligase. PMID 31285494, human cells: activity depends on both RING
proteins and their levels are interdependent. PMID 34647674: WDR26 and
RANBP9 cooperate to ubiquitinate HBP1 and GID4 is dispensable. PMID
11500377: HBP1 represses cyclin D1 and Wnt signaling by binding TCF/LEF
and inhibiting its DNA binding.

l09_gid supplied assembled ligase at a fixed rate. Replace that with
RMND5A:MAEA pairing and docking on a RING-less scaffold, so either
subunit limits every CTLH client, muskelin, HMGCS1 and LDHA included.
Add HBP1 as a client taken in the cytosol before nuclear entry, using the
same UBE2H charges and proteasomes. HBP1 that escapes binds free nuclear
TCF7L2 and keeps it from TBL Wnt sites and the MYC loop (l07_tcf7l2_myc).

Compare RMND5A supply on and off with a TCF7L2 pulse, which has no default
supply. Follow active ligase, nuclear HBP1, TBL occupancy and MYC. The
other HBP1 contacts, with LEF1 and with DNA, are left out, and the CCND1
footprint keeps its buffered TCF. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_gid import GidTagging, charged, idle, ligase
from runs.contributions.l09_turnover import Access, Process, free
from runs.contributions.l10_pias4_sumo import tcf
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class RingAssembly(Component):
    source = (
        "PMIDs 29911972 and 31285494 for the requirement, no rate. One "
        "RMND5A, one MAEA and one scaffold per ligase equivalent, with "
        "copy numbers in the ring-shaped assembly unresolved. Scaffold "
        "lumps GID8, RANBP9, WDR26, ARMC8 and GID4. RMND5B and RANBP10 "
        "are pooled out. Assume 1/(U T) for both encounters and no "
        "escape of an unpaired subunit from the finished ligase."
    )
    rmnd5a: Stock = reads_amount(U)
    maea: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    pair_up = cycle(rate=association * rmnd5a * maea,
                    per_cycle=[move(1, rmnd5a, pair), spend(1, maea)])
    complete = cycle(rate=association * pair * scaffold,
                     per_cycle=[move(1, scaffold, ligase), spend(1, pair)], publish_extent=True)


class NuclearEntry(Component):
    source = "Assume 2 T mean cytosolic residence and no export of HBP1."
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    entry = parameter(0.5 / T, nonnegative=True)
    enter = flow(source=outside, target=inside, rate=entry * outside, publish_total=True)


class TcfCapture(InhibitorBinding):
    source = (
        "PMID 11500377 for the contact and lost DNA binding. Assume one "
        "HBP1 per TCF7L2, 1 T unit encounter and 2 T residence. TCF7L2 "
        "already on DNA is captured only after it leaves."
    )


rmnd5a, maea, pair, scaffold, hbp1, tagged, busy, products = (
    cell.stock(cytosol, name, U) for name in (
        "free_rmnd5a", "free_maea", "rmnd5a_maea_pair", "ringless_ctlh_scaffold",
        "cytosolic_hbp1", "hbp1_ub4", "proteasome_hbp1", "hbp1_peptide_equivalents",
    )
)
partial_tags = tuple(cell.stock(cytosol, f"hbp1_ub_{i}", U) for i in range(1, 4))
nuclear = cell.stock(nucleus, "hbp1", U)
held = cell.stock(nucleus, "hbp1_tcf7l2", U)
stages = (hbp1, *partial_tags, tagged)
parts: tuple[Component, ...] = (
    RingAssembly(rmnd5a=rmnd5a, maea=maea, pair=pair, scaffold=scaffold,
                 ligase=ligase).named("l09_ctlh_ring_assembly"),
    *(synthesis(s, 0.1 * U / T, source="Assume supply matching the 0.1 U/T loss of 1 U ligase in l09_gid.")
      for s in (rmnd5a, maea, scaffold)),
    *(degradation(s, 0.1 / T, source="Borrow the 10 T ligase lifetime.") for s in (pair, scaffold)),
    *(degradation(s, 0.3 / T, source=(
        "PMID 31285494, RMND5A and MAEA levels are interdependent. Assume an "
        "unpaired subunit is lost three times faster than the pair."
    )) for s in (rmnd5a, maea)),
    *(GidTagging(enzyme=ligase, eligible=stages[i], tagged=stages[i + 1], charged=charged,
                 idle=idle).named(f"l09_ctlh_hbp1_ub_{i + 1}") for i in range(4)),
    Delivery(extracted=tagged, available=free, occupied=busy).named("l09_deliver_hbp1"),
    Process(bound=busy, free=free, products=products).named("l09_process_hbp1"),
    NuclearEntry(outside=hbp1, inside=nuclear).named("l09_hbp1_entry"),
    TcfCapture(inhibitor=nuclear, partner=tcf, bound=held).named("l09_hbp1_tcf7l2"),
    synthesis(hbp1, 0.05 * U / T, source="Assume modest constitutive HBP1 supply. No measured rate."),
    degradation(nuclear, 0.1 / T, source="Assume 10 T CTLH-independent nuclear lifetime."),
    *(Access(pool=s).named("l09_" + label + "_access") for s, label in (
        (rmnd5a, "free_rmnd5a"), (maea, "free_maea"), (pair, "rmnd5a_maea"),
        (scaffold, "ctlh_scaffold"), (hbp1, "cytosolic_hbp1"), (nuclear, "nuclear_hbp1"),
    )),
)
# Seed the subunits so that ligase completion starts at 0.09 U/T, near its
# 0.1 U/T loss. Four transfers are the l09_gid commitment proxy.
start: dict[Stock, Quantity] = {
    **{s: 0.3 * U for s in (rmnd5a, maea, pair, scaffold)},
    **{s: 0 * U for s in (*stages, busy, products, nuclear, held)},
}
