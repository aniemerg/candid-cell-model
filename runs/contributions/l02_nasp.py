"""CPX-26608 nominates two sNASP and one ASF1B. Distinguish
free sNASP dimerization from the histone-bearing complex. Use the
1:1:1:1 reconstituted form of PMID 35489058 for a selected nuclear
H3.1-H4 pulse, with one NASP monomer engaging loaded ASF1B.
Assume NASP release before CAF-1 transfer. No degradation advantage
quantified. Compare H3 K9 site delivery at fixed ASF1B and RBBP4.
Add shielded to both histone and ASF1B totals. Count twice the
homodimer and one per shielded state toward NASP.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l02_asf1b import held
from runs.contributions.l02_bgn import ProteoglycanRetention
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class SomaticNaspPair(Component):
    source = "Assume unit monomer depletion per T at 1 U and 2 T dimer residence."
    monomer: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    associate = parameter(0.5 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    join = cycle(rate=associate * monomer * monomer,
                 per_cycle=[spend(2, monomer), form(1, dimer)])
    split = cycle(rate=release * dimer, per_cycle=[spend(1, dimer), form(2, monomer)])


class NaspShield(ProteoglycanRetention):
    source = "Borrow CAF-1 assembly scales of 1/(U T) capture and 2 T residence."


free, pair, shielded = states = tuple(cell.stock(nucleus, name, U) for name in (
    "snasp_free", "snasp_dimer", "snasp_asf1b_h31_h4",
))
parts: tuple[Component, ...] = (
    Access(pool=held).named("asf1b_histone_access"),
    Access(pool=free).named("snasp_partition"),
    SomaticNaspPair(monomer=free, dimer=pair),
    NaspShield(core=held, partner=free, bound=shielded, off=0.5 / T),
    synthesis(free, 0 * U / T, source="Optional nuclear sNASP supply."),
    degradation(free, 0.1 / T, source="Assume free lifetime like ASF1B."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
