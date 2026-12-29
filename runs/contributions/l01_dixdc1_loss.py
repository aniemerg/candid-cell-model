"""Q155Q3. WNT3A-dependent protection of mobile DIXDC1.

PMID 20085589 reports decreased ubiquitination and proteasomal
turnover under canonical Wnt activation. Use the shared WNT3A:FZD5
contact as a proxy for that input with permissive downstream signaling.
Assume protection acts on tagging of free DIXDC1 only. The molecular
E3 is unresolved. No increased transcript or synthesis assigned.

At fixed DIXDC1 and donor input vary NOTUM and compare DVL2 release
and shared proteasome occupancy. Count mobile, polymer contact, tagged,
busy and peptide equivalents together. One package accompanies each
committed substrate, with tag recycling outside this comparison.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l01_dixdc1 import dixin
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_fzd5 import bound
from runs.contributions.l09_turnover import Access, Process, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ProtectedTagging(Component):
    source = (
        "Assume maximal 1/T turnover per active ligase with 1 U "
        "midpoints for client and precharged package, halved at 1 U "
        "occupied FZD5. No rescue after tagging. Use shared service."
    )
    ligase: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    package: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    midpoint = parameter(1 * U, within=(0.001, 1000))
    capacity = turnover * ligase * midpoint / (midpoint + signal)
    tag = cycle(rate=capacity * client / (1 * U + client) * package / (1 * U + package),
                per_cycle=[move(1, client, marked), spend(1, package)], publish_extent=True)


ligase, tagged, busy, products = states = tuple(cell.stock(cytosol, name, U) for name in (
    "unresolved_dixdc1_ligase", "dixdc1_tagged", "proteasome_dixdc1", "dixdc1_peptide_equivalents",
))
parts: tuple[Component, ...] = (
    ProtectedTagging(ligase=ligase, signal=bound, client=dixin, package=donor, marked=tagged),
    Access(pool=dixin).named("mobile_dixdc1_access"),
    Delivery(extracted=tagged, available=free, occupied=busy).named("deliver_dixdc1"),
    Process(bound=busy, free=free, products=products).named("process_dixdc1"),
    synthesis(ligase, 0 * U / T, source="Optional active tagging capacity."),
    degradation(ligase, 0.1 / T, source="Borrow 10 T lifetime from RFFL."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
