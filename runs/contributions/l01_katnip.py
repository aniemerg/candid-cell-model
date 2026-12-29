"""KATNIP residence on a subset of katanin-accessible microtubule sites.

O60303, PMID 26714646 reports microtubule binding and stabilization
by human KIAA0556 and association with katanin components. Test local
site masking as one possible mechanism without assigning direct
ATPase inhibition. At equal KATNA1 and KATNAL1 compare extraction,
repair and new ends as accessible KATNIP varies.

Count protected alongside free, KATNAL1-bound, gapped and repaired
sites and half the released end count. Sites are positions within
existing polymer. Binding neither adds nor removes a tubulin dimer.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_katanin import positions, polymer
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SiteProtection(Component):
    source = (
        "Assume one KATNIP per masked position and stable protein "
        "supply during the pulse. Use 1 T unit encounter at high "
        "polymer, 1 U lattice half-effect and 2 T residence. Assume "
        "the same footprint excludes either katanin route until release."
    )
    protein: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    protected: Stock = reads_amount(U)
    lattice: Stock = reads_amount(U)
    half = parameter(1 * U, within=(0.001, 1000))
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    occupy = cycle(rate=bind * protein * vacant * lattice / (half + lattice),
                   per_cycle=[move(1, vacant, protected), spend(1, protein)])
    vacate = cycle(rate=off * protected,
                   per_cycle=[move(1, protected, vacant), form(1, protein)])


protein = cell.stock(cytosol, "available_katnip", U)
protected = cell.stock(cytosol, "katnip_protected_position", U)
parts: tuple[Component, ...] = (
    SiteProtection(protein=protein, vacant=positions, protected=protected, lattice=polymer),
)
start: dict[Stock, Quantity] = {protein: 0 * U, protected: 0 * U}
