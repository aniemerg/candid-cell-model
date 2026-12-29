"""P08235 NR3C2. Aldosterone enters, loads cytoplasmic MR and leaves again.

l10_nr3c2 starts from aldosterone-bound nuclear MR dimers with no
origin. Add the missing route. Aldosterone crosses the cell boundary,
binds unliganded cytoplasmic MR, and two liganded receptors become
one nuclear dimer. Dimer release returns two receptors and two
steroids to the cytosol, from where the steroid can leave the cell.

PMID 3037703 (Arriza 1987) expressed human MR binds aldosterone and
glucocorticoids with high affinity. PMID 9501200 (GFP-MR in living
cells) and PMID 11350956 (HEK-293) found MR cytoplasmic and nuclear
without hormone and rapid nuclear accumulation with aldosterone.
PMID 8070376 (Lombes 1994, CV-1) measured a fivefold lower off-rate
of aldosterone than of glucocorticoids from human MR, and at least
100-fold more cortisol for half-maximal transactivation.

Cortisol from l08_hsd11b1 therefore occupies the same receptor and
leaves sooner. Count cortisol-held MR as unavailable in whichever
compartment it sits. Its own nuclear entry and output are unresolved
here and are not zero in cells. HSD11B2 is absent from this cell, so
no cortisol protection or cortisone block (PMID 11350956) is modeled.
The possible TBP contact is not used. No source ties it to this route.

Compare nuclear MR dimers, alpha-ENaC delivery and cortisol left
for GR at equal aldosterone exposure with and without a cortisol
pulse. Total MR is apo + liganded + cortisol-held + 2 per dimer
(SUMO1-marked dimers included). Implemented, not exercised.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, external, flow, form, move, parameter,
    reads_amount, spend,
)
from runs.contributions.l08_hsd11b1 import cortisol
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nr3c2 import mr
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MineralocorticoidTransit(Component):
    source = (
        "P08235 UniProtKB 2026_04 cytoplasm and nucleus. PMID 3037703, "
        "9501200, 11350956, 8070376 as in the module note. Measured: the "
        "fivefold ratio of steroid off-rates. Borrowed: 1/(U T) encounter "
        "and 2 T glucocorticoid residence from l10_nr3c1. Assumed: equal "
        "on-rates, 1/(U T) pairing with import of two liganded receptors, "
        "5 T nuclear dimer residence, 1/T passive steroid exit, and a "
        "bulk cytosolic steroid pool. Chaperone release and importin use "
        "are absorbed in the binding and pairing rates. Exposure is an "
        "endocrine input in U/T. Zero is a default, not a measurement."
    )
    ligand: Stock = reads_amount(U)
    rival: Stock = reads_amount(U)
    apo: Stock = reads_amount(U)
    liganded: Stock = reads_amount(U)
    blocked: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    exposure = parameter(0 * U / T, nonnegative=True)
    efflux = parameter(1 / T, nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    aldosterone_off = parameter(0.1 / T, nonnegative=True)
    cortisol_off = parameter(0.5 / T, nonnegative=True)
    pairing = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.2 / T, nonnegative=True)
    enter = flow(source=external("extracellular_aldosterone"), target=ligand,
                 rate=exposure, publish_total=True)
    leave = flow(source=ligand, target=external("extracellular_aldosterone"),
                 rate=efflux * ligand, publish_total=True)
    load = cycle(rate=binding * apo * ligand,
                 per_cycle=[move(1, apo, liganded), spend(1, ligand)])
    unload = cycle(rate=aldosterone_off * liganded,
                   per_cycle=[move(1, liganded, apo), form(1, ligand)])
    occupy = cycle(rate=binding * apo * rival,
                   per_cycle=[move(1, apo, blocked), spend(1, rival)])
    vacate = cycle(rate=cortisol_off * blocked,
                   per_cycle=[move(1, blocked, apo), form(1, rival)])
    translocate = cycle(rate=pairing * liganded * liganded,
                        per_cycle=[spend(2, liganded), form(1, dimer)],
                        publish_extent=True)
    recycle = cycle(rate=release * dimer,
                    per_cycle=[spend(1, dimer), form(2, apo), form(2, ligand)],
                    publish_extent=True)


aldosterone = cell.stock(cytosol, "aldosterone", U)
apo = cell.stock(cytosol, "cytoplasmic_apo_nr3c2", U)
liganded = cell.stock(cytosol, "cytoplasmic_aldosterone_nr3c2", U)
blocked = cell.stock(cytosol, "cortisol_nr3c2", U)
transit = MineralocorticoidTransit(
    ligand=aldosterone, rival=cortisol, apo=apo, liganded=liganded, blocked=blocked, dimer=mr,
).named("l08_nr3c2_ligand_transit")
# No NR3C2 translation is modeled. MR is tissue restricted, so the
# receptor cohort is an explicit input. The effective supply absorbs
# translation, folding and chaperone loading. Only apo MR is retired.
supply = synthesis(apo, 0 * U / T, source="Optional epithelial MR cohort. Zero is a default.")
loss = degradation(apo, 0.05 / T, source="Assume 20 T apo lifetime. Ligand-driven loss is omitted.")
parts: tuple[Component, ...] = (
    transit,
    Access(pool=apo).named("l08_nr3c2_apo_access"),
    Access(pool=aldosterone).named("l08_aldosterone_access"),
    supply,
    loss,
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (aldosterone, apo, liganded, blocked)}
