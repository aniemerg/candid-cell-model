"""Optional surface exposure of a finite ENO1 cohort.

Q9UBR2 EXP 736880 and IMP 736885. PMID 19433310 reports sequential
C-terminal removal from alpha- and gamma-enolases in a neuronal context.
Transfer the two cuts to accessible human ENO1 as a hypothesis. Keep
surface states distinct from the glycolytic pool. Localization alone
accounts for lost cytosolic capacity. No inference about catalytic
activity of the clipped protein, cell survival or extracellular signals.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_phgdh import eno1
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SurfaceTrimming(Component):
    source = (
        "R03 Q9UBR2 GO:0009986. Assume rapid surface presentation when "
        "enabled, no re-entry and locally permissive acidity. One residue "
        "per hydrolysis, water implicit. Choose 1 T per step at unit active "
        "protease with equal effective rates absent substrate-specific data."
    )
    internal: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    residues: Stock = reads_amount(U)
    protease: Stock = reads_amount(U)
    presentation = parameter(0 / T, nonnegative=True)
    initial = parameter(1 / (U * T), nonnegative=True)
    subsequent = parameter(1 / (U * T), nonnegative=True)
    expose = flow(source=internal, target=surface, rate=presentation * internal, publish_total=True)
    trim = cycle(
        rate=initial * protease * surface,
        per_cycle=[spend(1, surface), form(1, first), form(1, residues)],
    )
    finish = cycle(
        rate=subsequent * protease * first,
        per_cycle=[spend(1, first), form(1, second), form(1, residues)],
    )


# Index membrane-associated and released material in surface-specific
# handles. Residues remain outside cytosolic amino acid salvage.
active = cell.stock(cytosol, "surface_active_ctsz", U)
intact = cell.stock(cytosol, "surface_intact_eno1", U)
first = cell.stock(cytosol, "surface_eno1_minus_one", U)
second = cell.stock(cytosol, "surface_eno1_minus_two", U)
residues = cell.stock(cytosol, "surface_eno1_released_residues", U)
trimming = SurfaceTrimming(internal=eno1, surface=intact, first=first, second=second,
                           residues=residues, protease=active)
parts: tuple[Component, ...] = (
    trimming, Access(pool=eno1).named("eno1_access"),
    synthesis(active, 0 * U / T, source="Preactivated optional surface pulse only."),
    degradation(active, 0.1 / T, source="Assume 10 T lifetime relative to 1 T cleavage."),
)
# At fixed exposure compare intact, once-cut and twice-cut surface pools.
start: dict[Stock, Quantity] = {
    active: 0 * U, intact: 0 * U, first: 0 * U, second: 0 * U, residues: 0 * U,
}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_ctsz = measured_lifetime("CTSZ", active)
parts = life_ctsz.renew(parts)
start.update(life_ctsz.start)
