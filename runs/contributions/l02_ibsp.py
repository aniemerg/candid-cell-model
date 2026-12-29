"""R-HSA-4086204. PMID 18620053 reports apparent Kd about 13 nM
for recombinant BSP binding to triple-helical and fibrillar type I
collagen in vitro. Select native exposed sites in the C-cleaved pool.
Assume 100 nM/U local free ligand for this comparison. At 1/(U T)
association the derived off rate is 0.13/T. Ignore mineral nucleation.

Count one representative accessible site per collagen equivalent.
Use existing LOXL4 substrate allocation. During occupancy treat the
unit as outside the freely accessible enzyme pool, an assumption about
matrix retention rather than measured inhibition. Count one IBSP and
one collagen equivalent per complex.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_pcolce2 import collagen
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BoneSialoprotein(Component):
    source = __doc__
    ligand: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.13 / T, nonnegative=True)
    bind = cycle(rate=capture * ligand * site,
                 per_cycle=[move(1, ligand, retained), spend(1, site)], publish_extent=True)
    detach = cycle(rate=off * retained, per_cycle=[move(1, retained, ligand), form(1, site)])


ibsp = cell.stock(cytosol, "matrix_ibsp", U)
bound = cell.stock(cytosol, "matrix_ibsp_collagen_i", U)
route = BoneSialoprotein(ligand=ibsp, site=collagen, retained=bound)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {ibsp: 0 * U, bound: 0 * U}
