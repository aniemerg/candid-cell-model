"""P17655, Q96MP8. PMID 36964131, human cells. KCTD7–CUL3–RBX1
ubiquitination restrains calpain, with CAPNS1 interaction implicated.
Approximate weaker pairing by exclusion of tagged free CAPN2 until
tag removal. No change to calcium gating or unpaired loss hazard.

Compare paxillin and talin cuts and CAPN1 pairing at equal small and
catalytic chain pulses. Count CAPN2 free, tagged, resting, active and
lost. Donor packages leave the tracked system on reset or turnover.
Liver total copies (PMID 35579278) do not specify free CAPN2 or U.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l09_capns1 import two
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_spop import Assembly, Tagging, core_c
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CalpainReset(Component):
    source = (
        "Assume buffered tag removal restores free CAPN2 in 1 T, "
        "the same scale as unit CAPNS1 pairing. DUB identity unknown."
    )
    tagged: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    reset = parameter(1 / T, nonnegative=True)
    remove = flow(source=tagged, target=free, rate=reset * tagged, publish_total=True)


adaptor, active, marked = states = tuple(cell.stock(cytosol, name, U) for name in (
    "available_kctd7_sets", "active_kctd7_cul3", "ubiquitinated_unpaired_capn2",
))
# Borrow paired core allocation and one charged donor package per client
# from SPOP, not a measurement of ligase stoichiometry or chain length.
parts: tuple[Component, ...] = (
    Assembly(core=core_c, adaptor=adaptor, active=active).named("assemble_kctd7"),
    Tagging(ligase=active, donor=donor, client=two, tagged=marked).named("tag_capn2"),
    CalpainReset(tagged=marked, free=two),
    Access(pool=marked).named("tagged_capn2_access"),
    Access(pool=adaptor).named("kctd7_access"),
    synthesis(adaptor, 0 * U / T, source="Optional cytosolic KCTD7 pulse."),
    degradation(adaptor, 0.1 / T, source="Assume 10 T adaptor lifetime."),
    degradation(active, 0.1 / T, source="Assume intact retirement on same timescale."),
    degradation(marked, 0.5 / T, source="Same 2 T lifetime as unpaired CAPN2."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
