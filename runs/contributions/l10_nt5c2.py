"""ATP-activated IMP hydrolysis feeds the inosine arm of PNP.

Compare IMPDH1 and PNP extents at matched IMP and different ATP.
Follow one purine through intracellular inosine and its downstream
base. Each hydrolysis releases one phosphate that PNP can consume.
ATP is an allosteric signal only. No extracellular NT5E access here.

MAR04449 RHEA:27715. GMP from GMPS or cGMP hydrolysis can reach
PNP through guanosine, competing with GMPR and GUK1. Assume equal
apparent IMP and GMP affinity pending matched hydrolysis data.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l09_ada2 import inside
from runs.contributions.l01_pnp import guanosine
from runs.contributions.l03_pde1a import gmp
from runs.contributions.l10_exchange import atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_impdh1 import imp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ImpHydrolysis(Component):
    source = (
        "P49902 RHEA:12484. PMID 1659319 human cytosolic nucleotidase "
        "also supports phosphotransfer. Borrow ATP-activated apparent "
        "IMP Km 20 micromolar as a hydrolysis proxy at 100 micromolar/U. "
        "Exclude acceptor transfer in the low-nucleoside limit. Following "
        "PMID 21396942 model only activator-bound activity, omitting the "
        "83 micromolar unactivated regime. Assume 1 U ATP midpoint and "
        "1/T saturated turnover, with Mg and water buffered."
    )
    enzyme: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    guanylate: Stock = reads_amount(U)
    guanosine: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _capacity = turnover * enzyme * signal / (1 * U + signal)
    _load = 0.2 * U + substrate + guanylate
    release = cycle(rate=_capacity * guanylate / _load,
                    per_cycle=[move(1, guanylate, guanosine), form(1, phosphate)],
                    publish_extent=True)
    hydrolyze = cycle(rate=_capacity * substrate / _load,
                      per_cycle=[move(1, substrate, product), form(1, phosphate)],
                      publish_extent=True)


active = cell.stock(cytosol, "active_nt5c2_sites", U)
reaction = ImpHydrolysis(enzyme=active, signal=atp_c, substrate=imp,
                         guanylate=gmp, guanosine=guanosine,
                         product=inside, phosphate=phosphate_c)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(active, 0.05 * U / T, source="Assume maintenance of one U assembled sites."),
    degradation(active, 0.05 / T, source="Borrow PNP 20 T illustrative lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U}
