"""PMID 16227972, gigaxonin recognition and proteasome-dependent
loss of the MAP1B light chain. Select soluble processed neuronal
MAP1B as in l01_map1b_eb. Test only the exposed EB-free cohort.
Track residual heavy chain apart from tagged light chain without
claiming it is itself degraded or assigning further activity.

Compare EB1 and EB3 availability and proteasome occupancy at equal
translation across GAN pulses. Count every intact precursor unit in
both chain totals. Each commitment releases one heavy chain and one
tagged light chain. Follow only the latter through shared processing.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_cap import product
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_spop import Assembly, core_c
from runs.contributions.l09_turnover import Access, Process, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LightCommitment(Component):
    source = (
        "Use paired CUL3-RBX1 convention of KLHL5 for one competent "
        "gigaxonin set. Assume tagging coincides with chain separation, "
        "one precharged ubiquitin package and 1/(U² T) dilute transfer. "
        "Ligase remains intact, residual heavy chain fate unresolved."
    )
    ligase: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    heavy: Stock = reads_amount(U)
    light: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    tag = cycle(rate=transfer * ligase * substrate * donor,
                per_cycle=[move(1, substrate, heavy), form(1, light), spend(1, donor)], publish_extent=True)


gan, active, heavy, light, held, products = states = tuple(cell.stock(cytosol, name, U) for name in (
    "gigaxonin_sets", "cul3_gigaxonin", "map1b_residual_hc",
    "tagged_map1b_lc", "proteasome_map1b_lc", "processed_map1b_lc",
))
parts: tuple[Component, ...] = (
    Assembly(core=core_c, adaptor=gan, active=active).named("assemble_gigaxonin"),
    LightCommitment(ligase=active, substrate=product, donor=donor, heavy=heavy, light=light),
    Delivery(extracted=light, available=free, occupied=held).named("deliver_map1b_lc"),
    Process(bound=held, free=free, products=products).named("process_map1b_lc"),
    Access(pool=gan).named("gigaxonin_access"),
    synthesis(gan, 0 * U / T, source="Optional neuronal adaptor pulse."),
    degradation(gan, 0.05 / T, source="Assume 20 T free adaptor lifetime."),
    degradation(active, 0.05 / T, source="Assume paired ligase retires intact after mean 20 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
