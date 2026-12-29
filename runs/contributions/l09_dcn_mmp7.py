"""R-HSA-2534248. PMID 9148753 reports Km 10–12 micromolar,
MMP7 efficiency 30.5 per micromolar per hour, 4.5 times MMP2
or MMP3 in vitro. Select two existing active pools and assume
pericellular overlap. Borrow only that ratio for free decorin,
leaving concentration and T uncalibrated. Track TGF-beta1 release
on a separate bound cohort, distinct from the beta2/3 pools.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_mmp7 import active as matrilysin
from runs.contributions.l02_mmp15 import active as gelatinase
from runs.contributions.l02_dcn import dcn
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DecorinMobilization(Component):
    source = (
        "Low substrate approximation. Assume MMP2 0.1/(U T) on "
        "the matrix turnover scale. Assume one mature dimer per "
        "bound core and unchanged susceptibility with ligand present. "
        "Count one fragment set per cut irrespective of product number."
    )
    enzyme: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    fragments: Stock = reads_amount(U)
    activity = parameter(0.1 / (U * T), nonnegative=True)
    cleave = cycle(rate=activity * enzyme * free, per_cycle=[move(1, free, fragments)])
    liberate = cycle(rate=activity * enzyme * complexed,
                     per_cycle=[spend(1, complexed), form(1, fragments), form(1, ligand)],
                     publish_extent=True)


complexed = cell.stock(cytosol, "matrix_tgfb1_dcn", U)
ligand = cell.stock(cytosol, "matrix_tgfb1_mature_dimer", U)
two = cell.stock(cytosol, "matrix_mmp2_dcn_fragment_sets", U)
seven = cell.stock(cytosol, "matrix_mmp7_dcn_fragment_sets", U)
parts: tuple[Component, ...] = (
    Access(pool=complexed).named("tgfb1_dcn_access"),
    *(DecorinMobilization(enzyme=e, free=dcn, complexed=complexed, ligand=ligand,
                          fragments=f, activity=k / (U * T)).named(name)
      for name, e, f, k in (("dcn_mmp2", gelatinase, two, 0.1), ("dcn_mmp7", matrilysin, seven, 0.45))),
)
# Compare collagen II decorin capture at matched protease amounts.
# Free plus bound mature ligand is conserved.
start: dict[Stock, Quantity] = {s: 0 * U for s in (complexed, ligand, two, seven)}
