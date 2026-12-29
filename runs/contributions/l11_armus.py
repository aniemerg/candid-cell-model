"""Link the existing LC3-PE closure/fusion interval to RAB7A recycling.

Armus samples the closed cargo cohort until fusion removes its docking
surface. At equal closure, delayed SNARE reuse prolongs GAP access.
Compare PDZD8 lipid transfer while holding MCC supply fixed. Neither
LC3-PE nor the competing Rac1 effector surface is consumed by hydrolysis.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l08_mcc import gdp, gtp
from runs.contributions.l09_phagophore import closed
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ArmusReset(Component):
    source = (
        "Reactome R-HSA-8854255, PMID 23562278 Armus recruitment by LC3 "
        "and competition by active Rac1 during autophagy. Assume fast "
        "binding with equal half-saturation at 0.5 U, half a patch pulse, "
        "and negligible site depletion. Consider only Armus at unfused "
        "closed carriers contacting the shared endolysosomal Rab pool. "
        "Borrow TBC1D15 catalytic scale and existing Rab allocation. "
        "Buffer water. Do not infer a monotonic effect on fusion."
    )
    enzyme: Stock = reads_amount(U)
    carriers: Stock = reads_amount(U)
    competitor: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    catalytic = parameter(0.5 / (U * T), nonnegative=True)
    _local = enzyme * carriers / (carriers + competitor + 0.5 * U)
    hydrolyze = cycle(rate=catalytic * _local * loaded,
                      per_cycle=[move(1, loaded, spent), form(1, pi)], publish_extent=True)


armus = cell.stock(cytosol, "recruitable_tbc1d2a", U)
rac = cell.stock(cytosol, "rac1_gtp", U)
route = ArmusReset(enzyme=armus, carriers=closed, competitor=rac, loaded=gtp, spent=gdp, pi=phosphate_c)
supply = synthesis(armus, 0.01 * U / T, source="Assume dilute 0.1 U Armus at steady supply.")
loss = degradation(armus, 0.1 / T, source="Assume 10 T mean lifetime as for TBC1D15.")
parts: tuple[Component, ...] = (route, supply, loss)
# Active Rac1 is a fixed optional competitor during the short closure pulse.
start: dict[Stock, Quantity] = {armus: 0.1 * U, rac: 0 * U}
