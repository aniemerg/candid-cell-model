"""Filtered albumin lets NEDD4L retire ClC-5, which slows endosomal chloride loading.

P51795, PMID 15489223 (Hryciw et al. 2004, opossum kidney proximal tubule
cells and Xenopus oocytes): the ClC-5 C terminus binds NEDD4 and NEDD4L,
NEDD4L lowers ClC-5 surface expression, and a physiological albumin load
(10 ug/ml) raises surface ClC-5 together with its ubiquitination, NEDD4L
amount and proteasome activity. Blocking either the lysosome or the
proteasome lowers albumin uptake. The UniProt PTM line reads: ubiquitinated
by NEDD4L in the presence of albumin, promoting endocytosis and proteasomal
degradation.

The cell holds the active NEDD4L of l09_nedd4l, which retires ULK1, and the
endosomal ClC-5 sites of l08_clcn5, which had only a basal loss. Join them,
with the filtered albumin of l10_cubn_alb read as the condition. So a
proximal tubule albumin load now lowers ClC-5, endosomal chloride and the
protons it returns to the cytosol, and takes NEDD4L and proteasome capacity
away from ULK1 and the other clients.

Both the ClC-5 cohort and filtered albumin start at zero, so the default
cell is unchanged. At a fixed ClC-5 pulse compare endosomal chloride and the
NEDD4L left for ULK1 across albumin loads. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l08_clcn5 import active
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_nedd4l import ligase
from runs.contributions.l09_turnover import Access, Process, free
from runs.contributions.l10_cubn_alb import filtered
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AlbuminGatedTagging(Component):
    source = (
        "PMID 15489223 for the ligase, the albumin requirement and the "
        "proteasomal fate. No rate is reported. Borrow the generic "
        "1/(U² T) transfer of l09_spop with one precharged package "
        "standing for the chain, and assume a half response at 1 U "
        "filtered albumin, the reference amount, with no mapping from "
        "ug/ml. Only the low-load branch is modeled: the same paper "
        "found that 100 and 1000 ug/ml lowered ClC-5 and NEDD4L again, "
        "which would need the transcriptional arm this leaves out. "
        "Albumin is read and not consumed. Endocytosis before "
        "degradation is lumped into one step, and NEDD4 is left out "
        "because the oocyte current change needed NEDD4L."
    )
    ligase: Stock = reads_amount(U)
    albumin: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    tag = cycle(
        rate=transfer * ligase * client * donor * albumin / (half + albumin),
        per_cycle=[spend(1, client), spend(1, donor), form(1, tagged)],
        publish_extent=True,
    )


tagged, busy, products = (
    cell.stock(cytosol, name, U) for name in (
        "tagged_clcn5", "proteasome_clcn5", "clcn5_peptide_equivalents",
    )
)
# ClC-5 keeps its declaration, start and policy in l08_clcn5, NEDD4L in
# l09_nedd4l, the packages in l09_fem1a and filtered albumin in l10_cubn_alb.
parts: tuple[Component, ...] = (
    AlbuminGatedTagging(ligase=ligase, albumin=filtered, client=active, donor=donor,
                        tagged=tagged).named("l09_nedd4l_tags_clcn5"),
    Delivery(extracted=tagged, available=free, occupied=busy).named("l09_deliver_clcn5"),
    Process(bound=busy, free=free, products=products).named("l09_process_clcn5"),
    Access(pool=tagged).named("l09_tagged_clcn5_access"),
)
# Count each tagged and proteasome-bound unit in the ClC-5 site total until
# it is digested, with its one ubiquitin package.
start: dict[Stock, Quantity] = {s: 0 * U for s in (tagged, busy, products)}
