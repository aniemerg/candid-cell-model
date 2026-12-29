"""At fixed tubulin input compare dimer capture with and without delivery.

Count each loaded unit once for tubulin and once for CKAP5 alongside
both spindle bridge variants. Free dimer also supplies IFT74/81 and
basal growth. The turnover helpers act only on uncommitted polymerase.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_bridge import ckap5
from runs.contributions.l06_ift74 import soluble, polymer
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class TubulinDelivery(Component):
    source = (
        "Q14008 rows 414569 IEA and 414585 TAS. PMC2311386 single-molecule "
        "XMAP215 studies found a 1:1 soluble tubulin complex and repeated "
        "addition. Borrow the stoichiometry for human CKAP5. Pool end "
        "residence and rapid reuse, assuming accessible ends and buffered "
        "nucleotides. Use 1/T capture at unit polymerase, twice basal "
        "growth. Assume delivery twice as likely as premature release, "
        "with capacity for both. l01_cltb and l06_ift74 allocate inputs."
    )
    free: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    lattice: Stock = reads_amount(U)
    capacity = parameter(2 / T, nonnegative=True)
    access = share(loaded, capacity=capacity * loaded, grant=proportional)
    binding = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    incorporation = parameter(1 / T, nonnegative=True)
    capture = cycle(rate=binding * free * dimer,
                    per_cycle=[spend(1, free), spend(1, dimer), form(1, loaded)])
    detach = cycle(rate=escape * loaded,
                   per_cycle=[spend(1, loaded), form(1, free), form(1, dimer)])
    extend = cycle(rate=incorporation * loaded,
                   per_cycle=[spend(1, loaded), form(1, free), form(1, lattice)], publish_extent=True)


loaded = cell.stock(cytosol, "ckap5_tubulin_dimer", U)
delivery = TubulinDelivery(free=ckap5, dimer=soluble, loaded=loaded, lattice=polymer)
supply = synthesis(ckap5, 0.02 * U / T, source="Assume supply balances the 1 U free reference.")
loss = degradation(ckap5, 0.02 / T, source="Assume long 50 T lifetime while unbound.")
parts: tuple[Component, ...] = (delivery, supply, loss)
start: dict[Stock, Quantity] = {loaded: 0 * U}
