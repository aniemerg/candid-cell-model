"""Q9GZN7 ROGDI. One linker pool decides between DMXL1 and DMXL2 mRAVE.

PMID 40049412 (Winkley et al. 2025, J Biol Chem; co-immunoprecipitation
in mammalian cells and replacement of Rav2 in yeast): ROGDI binds the
N-terminal domains of both Rabconnectin-3 alpha (DMXL1 or DMXL2) and
beta (WDR7) and partly sits with Rabconnectin-3 alpha on acidic
lysosomes. PMID 40646309 (Nardone et al. 2025, Nat Struct Mol Biol):
mRAVE is DMXL1 or DMXL2, WDR7 and the central linker ROGDI, and the
trimer binds V1 and VO and catalyzes their assembly when proton
gradients dissipate.

Binding to either partner is a physical interaction. The demonstrated
change in activity belongs to the complete trimer, so no activity is
given to ROGDI alone or to a two-chain intermediate. l10_rave supplies
the DMXL1 trimer as one effective rate, and l11_dmxl2 builds the DMXL2
trimer from free DMXL2, ROGDI and WDR7. Build the DMXL1 trimer the same
way from the same free ROGDI and WDR7. The two paralogs then compete for
one linker and one beta chain, and whichever trimer forms feeds its own
V-ATPase assembly route and the pump ATP demand that l10_rave controls.

Also give free ROGDI the loss it lacked and an optional supply. All
inputs here are zero by default. For a linker-limited comparison set
the l10_rave effective supply to zero, supply DMXL1, DMXL2 and WDR7 at
matched amounts and vary ROGDI. One ROGDI is counted in each trimer of
either kind, free or engaged with V1 and VO.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_rave import rave
from runs.contributions.l11_dmxl2 import linker, partner
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Dmxl1RaveAssembly(Component):
    source = (
        "PMID 40646309 composition, one of each chain. No assembly rate "
        "is reported. Borrow the one-step 1/(U U T) trimer assembly of "
        "l11_dmxl2 so the paralogs differ by supply alone. Binary "
        "ROGDI contacts (PMID 40049412) are pooled into that step."
    )
    scaffold: Stock = reads_amount(U)
    linker: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    catalyst: Stock = reads_amount(U)
    assembly = parameter(1 / (U * U * T), nonnegative=True)
    build = cycle(rate=assembly * scaffold * linker * partner,
                  per_cycle=[move(1, scaffold, catalyst), spend(1, linker), spend(1, partner)],
                  publish_extent=True)


scaffold = cell.stock(cytosol, "available_dmxl1", U)
parts: tuple[Component, ...] = (
    Dmxl1RaveAssembly(scaffold=scaffold, linker=linker, partner=partner,
                      catalyst=rave).named("l06_rogdi_dmxl1_mrave_assembly"),
    synthesis(scaffold, 0 * U / T, source="Optional free DMXL1 cohort beside the l10_rave effective trimer supply."),
    degradation(scaffold, 0.1 / T, source="Assumed 10 T free lifetime. The trimer keeps the l10_rave loss."),
    synthesis(linker, 0 * U / T, source="Optional ROGDI supply. No Translation makes it yet."),
    degradation(linker, 0.1 / T, source="Assumed 10 T lifetime of unbound ROGDI. Trimer-bound ROGDI follows the trimer."),
    Access(pool=scaffold).named("l06_available_dmxl1_access"),
)
start: dict[Stock, Quantity] = {scaffold: 0 * U}
