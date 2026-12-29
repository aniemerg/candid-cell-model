"""Surface-bound MMP2 maturation delays both gelatin turnover and MMP14 reuse.

Reactome R-HSA-1604368, PMID 2269296 and 8314771. Keep the singly
TIMP2-loaded MMP14 dimer from l02_mmp14_timp2 through the second cut.
The soluble MMP15 route retains its own maturation law. With a precursor
pulse, first minus second counts soluble and surface intermediate together.
Each retained or mature complex holds two MMP14, one TIMP2 and one MMP2.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l02_mmp14_timp2 import one, retained
from runs.contributions.l02_mmp15 import active, second
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BoundGelatinase(Component):
    source = (
        "Effective autocleavage per bound intermediate, borrowing the "
        "soluble 2 T processing time without resolving neighbors. Assume "
        "1 T product residence before release to the free active pool. "
        "Compare gelatin loss across release rates at fixed first cleavage."
    )
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    peptide: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    finish = parameter(0.5 / T, nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    cut = cycle(rate=finish * substrate,
                per_cycle=[move(1, substrate, product), form(1, peptide)], publish_extent=True)
    leave = cycle(rate=release * product,
                  per_cycle=[move(1, product, enzyme), form(1, scaffold)], publish_extent=True)


mature = cell.stock(cytosol, "surface_mmp14_pair_timp2_mature_mmp2", U)
route = BoundGelatinase(substrate=retained, product=mature, peptide=second,
                        scaffold=one, enzyme=active)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {mature: 0 * U}
