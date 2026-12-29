"""R-HSA-5333658. PMID 19651769 reports a neuronal clathrin,
AP1 and clavesin complex and lipid binding by the CLVS1 domain.
Assume the assembled complex can sample the late endosome.
Use a neuronal AP1A tetramer instead of the epithelial AP1B
cohort. Share mobile clathrin as in EPN3. Compare FIG4 access
at fixed PIKfyve input with and without available CLVS1.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_mtmr6 import bis
from runs.contributions.l08_ap1b import lattice
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class ClavesinContact(Component):
    source = (
        "Assume one clathrin unit, AP1 tetramer and CLVS1 per "
        "competent site, one PI(3,5)P2 held per contact. Borrow "
        "EPN3 1 T unit-input recruitment and 2 T residence. "
        "Release lipid before coat dissociation. No hydrolysis."
    )
    protein: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    coat: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    assembly = parameter(1 / (U * U * T), nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    assemble = cycle(rate=assembly * protein * adaptor * coat,
                     per_cycle=[move(1, protein, complexed), spend(1, adaptor), spend(1, coat)])
    split = cycle(rate=release * complexed,
                  per_cycle=[move(1, complexed, protein), form(1, adaptor), form(1, coat)])
    bind = cycle(rate=capture * complexed * lipid,
                 per_cycle=[move(1, complexed, bound), spend(1, lipid)], publish_extent=True)
    detach = cycle(rate=release * bound,
                   per_cycle=[move(1, bound, complexed), form(1, lipid)])


protein, adaptor, assembled, bound = states = tuple(
    cell.stock(cytosol, name, U) for name in
    ("free_clvs1", "neuronal_ap1a", "clvs1_ap1_clathrin", "clvs1_ap1_clathrin_pi35p2")
)
parts: tuple[Component, ...] = (
    ClavesinContact(protein=protein, adaptor=adaptor, coat=lattice,
                    complexed=assembled, lipid=bis, bound=bound),
    Access(pool=assembled).named("clvs1_coat_access"),
    Access(pool=protein).named("clvs1_access"),
    Access(pool=adaptor).named("neuronal_ap1a_access"),
    *(synthesis(s, 0 * U / T, source="Optional neuronal pulse.") for s in (protein, adaptor)),
    *(degradation(s, 0.05 / T, source="Assume 20 T idle lifetime. Hepatocyte hours unmapped.")
      for s in (protein, adaptor)),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
