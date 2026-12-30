"""R-HSA-965067. THTPA:Mg2+ hydrolyzes ThTP to TDP, into the pool PDC loads from.

What limits the step and what sees its product. The incoming substrate
is thiamine triphosphate, and the product TDP is the same cytosolic
thiamine diphosphate l06_tpk1 owns and makes by the UTP-dependent TPK1
route. So this is a second, phosphotransfer-independent supply to one
cofactor pool: what it adds is exchanged into the matrix by SLC25A19 and
loaded onto apo-PDC there, so pyruvate oxidation is the next use of the
product. The two routes are not interchangeable in what they consume.
TPK1 spends cytosolic UTP, which l03_rhot2 also draws on through the
shared policy in l06_tpk1; this one spends only ThTP and releases
phosphate into the cytosolic pool l10_nak owns. When ThTP runs out the
cofactor supply falls back on the UTP route alone.

Measured. PMID 11827967, Lakaye et al., J Biol Chem 277:13771-7, 2002,
"Molecular characterization of a specific thiamine triphosphatase widely
expressed in mammalian tissues": a specific, Mg2+-dependent cytosolic
thiamine triphosphatase that hydrolyzes ThTP to ThDP and inorganic
phosphate and is expressed across mammalian tissues. That fixes the
compartment, the reaction and its two products, and the specificity is
why no other nucleoside triphosphate is given to this component.
Reactome R-HSA-965067 names THTPA Q9BU02 as the catalyst group, held and
not consumed here, which is why the enzyme is retained each cycle.

Assumed, and replaceable. Magnesium is buffered, as l06_tpk1 assumes for
the same cytosol: the Mg2+ the measured enzyme requires is treated as
non-limiting, so this rate would overstate hydrolysis in a magnesium-poor
cytosol. The 1/(U T) constant is the cell's convention of fractional
turnover at unit partners, borrowed from l06_tpk1's own transfer scale,
not a measured kcat/Km: the paper's kinetics are in µM and s-1 and have
no mapping to U and T here. The 0.1 U ThTP start is an assumption set
deliberately low, since ThTP is a minor fraction of cell thiamine beside
the diphosphate; it is an estimate to be replaced by a measured ratio,
not a prediction. Its effective supply absorbs ThTP formation, which is
not resolved in this cell and is attributed in the literature to
mitochondrial sources rather than to a cytosolic synthetase; with no
owner for that process, a steady supply balanced against hydrolysis is
the conservative stand-in, and it is what keeps the step from being a
single decaying pulse. THTPA's own synthesis and degradation borrow the
0.05 U/T and 0.05 /T that l06_tpk1 uses for TPK1 and SLC25A19, so the
enzyme holds 1 U; no translation makes it, so this file owns both.

Implemented and parsed only, not exercised.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_turnover import shared_draws
from runs.contributions.l06_tpk1 import tpp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ThtpHydrolysis(Component):
    source = (
        "Measured: PMID 11827967 (J Biol Chem 2002) characterizes a "
        "specific Mg2+-dependent cytosolic thiamine triphosphatase that "
        "hydrolyzes ThTP to ThDP and Pi; Reactome R-HSA-965067 gives "
        "THTPA Q9BU02 as the catalyst group, retained. Borrowed: the "
        "1/(U T) fractional turnover at unit partners from l06_tpk1's "
        "transfer scale, in place of a kcat/Km with no mapping to U and "
        "T. Assumed: buffered magnesium, as l06_tpk1 assumes for this "
        "same cytosol, so the rate overstates hydrolysis where Mg2+ is "
        "scarce. One ThTP gives one TDP and one phosphate."
    )
    enzyme: Stock = reads_amount(U)
    thtp: Stock = reads_amount(U)
    tdp: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    hydrolysis = parameter(1 / (U * T), nonnegative=True)
    cut = cycle(
        rate=hydrolysis * enzyme * thtp,
        per_cycle=[spend(1, thtp), form(1, tdp), form(1, phosphate)],
        publish_extent=True,
    )


thtpa = cell.stock(cytosol, "active_thtpa", U)
thtp = cell.stock(cytosol, "thiamine_triphosphate", U)
# Newly supplied THTPA must acquire Mg(2+) before catalysis.
# The initial competent amount already includes its ligand. bl_cof_thtpa
# releases it on retirement using this same hazard for occupied sites.
from runs.expression_inventory import cytosol as thtpa_location
from runs.nuclear_inventory import cell as thtpa_inventory
from runs.contributions.l09_turnover import Access as thtpa_access
thtpa_unloaded = thtpa_inventory.stock(thtpa_location, "thtpa_unloaded", U)
thtpa_retirement = 0.05 / T

parts: tuple[Component, ...] = (
    # The TDP formed goes to l06_tpk1's cytosolic pool and the phosphate to
    # l10_nak's; this file declares neither and adds no policy to either.
    ThtpHydrolysis(enzyme=thtpa, thtp=thtp, tdp=tpp_c, phosphate=phosphate_c)
    .named("l10_thtpa_hydrolysis"),
    synthesis(thtp, 0.1 * U / T, source="Assumed effective ThTP supply; no owner for its formation."),
    synthesis(thtpa_unloaded, 0.05 * U / T, source="Borrow l06_tpk1 delivery at 1 U active protein."),
    degradation(thtpa_unloaded, thtpa_retirement, source="Borrow l06_tpk1 loss rate for TPK1 and SLC25A19."),
)
start: dict[Stock, Quantity] = {thtpa: 1 * U, thtp: 0.1 * U}
start[thtpa_unloaded] = 0 * U
parts = (*parts,
    thtpa_access(pool=thtpa_unloaded).named("bl_thtpa_unloaded_access"),
    thtpa_access(pool=thtpa).named("bl_thtpa_competent_access"),
)

parts = (*parts, *shared_draws(thtp))
