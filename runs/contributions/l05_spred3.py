"""Q2MJR0 SPRED3. Palmitoyl-CoA through ZDHHC17 sets its membrane pool.

Butland et al. 2014 (PMID 24705354, Hum Mol Genet; the entry
reference, interaction screen with validation in cells): SPRED3
interacts with the palmitoyl acyltransferase ZDHHC17 (HIP14) and is
palmitoylated by it. UniProt places SPRED3 at the cell membrane as a
peripheral protein. Kato et al. 2003 (Biochem Biophys Res Commun
302:767; mouse Spred-3, transfected cells): Spred-3 suppresses
growth-factor-induced ERK activation, less strongly than Spred-1 or
Spred-2, and lacks a working KIT-binding domain.

Determining substrate: cytosolic palmitoyl-CoA (l03_bbox1), one per
SPRED3, transferred by active Golgi ZDHHC17 (l11_zdhhc17), which is
retained. One CoA is returned. That the palmitate is what holds
SPRED3 at the membrane is assumed from its peripheral localization.
A first-order removal returns SPRED3 to the soluble pool with one
free palmitate. It stands for an unidentified thioesterase.

Consumer of the modified state: neurofibromin. Membrane SPRED3 is
given the SPRED1 mechanism of l05_spred1, holding one mobile
neurofibromin whose GAP activity resets NRAS-GTP. This step is by
homology of the EVH1 domain. Neurofibromin binding is shown for
SPRED1 (PMID 22751498) and is not shown for SPRED3 in the sources
used here. The ERK suppression is measured; this route to it is
assumed. The weaker activity of Spred-3 is not represented.

So palmitoyl-CoA supply and ZDHHC17 amount decide how much
neurofibromin SPRED3 can bring to NRAS, and SPRED3 competes with
SPRED1 and SPRED2 for the one mobile neurofibromin pool. SPRED3
starts absent with zero supply, and ZDHHC17 is itself an optional
cohort. Compare NRAS-GTP reset and SHOC2 loading at equal SPRED3
across ZDHHC17 and palmitoyl-CoA. Illustrative, untested.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_spred2 import gdp, nf1, nras, phosphate_c
from runs.contributions.l05_pnpla2 import palmitate
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_zdhhc17 import active as zdhhc17, acyl_c, coa
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PalmitoylGatedAdaptor(Component):
    source = (
        "Q2MJR0, PMID 24705354. No rate is measured for SPRED3. "
        "Borrowed: the SNAP25 transfer scale 1/(U^2 T) of l11_zdhhc17, "
        "and from l05_spred1 the 1/(U T) capture, 2 T residence and "
        "1/(U T) GAP scale of held neurofibromin. Assumed: one "
        "palmitate per SPRED3 and a 10 T acyl lifetime on the free "
        "adaptor. Neurofibromin-bound SPRED3 keeps its palmitate. "
        "Each NRAS keeps its GDP. Water buffered."
    )
    enzyme: Stock = reads_amount(U)
    soluble: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    membrane: Stock = reads_amount(U)
    fatty_acid: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    removal = parameter(0.1 / T, nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    turnover = parameter(1 / (U * T), nonnegative=True)
    acylate = cycle(rate=activity * enzyme * soluble * donor,
                    per_cycle=[move(1, soluble, membrane), move(1, donor, carrier)],
                    publish_extent=True)
    strip = cycle(rate=removal * membrane,
                  per_cycle=[move(1, membrane, soluble), form(1, fatty_acid)])
    tether = cycle(rate=capture * membrane * mobile,
                   per_cycle=[move(1, mobile, held), spend(1, membrane)], publish_extent=True)
    release = cycle(rate=off * held,
                    per_cycle=[move(1, held, mobile), form(1, membrane)])
    reset = cycle(rate=turnover * held * loaded,
                  per_cycle=[move(1, loaded, spent), form(1, pi)], publish_extent=True)


soluble, membrane, held = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "unacylated_spred3", "membrane_palmitoyl_spred3", "spred3_neurofibromin",
    )
)
parts: tuple[Component, ...] = (
    PalmitoylGatedAdaptor(
        enzyme=zdhhc17, soluble=soluble, donor=acyl_c, carrier=coa, membrane=membrane,
        fatty_acid=palmitate, mobile=nf1, held=held, loaded=nras, spent=gdp, pi=phosphate_c,
    ).named("l05b_spred3_palmitoyl_gate"),
    Access(pool=soluble).named("l05b_spred3_access"),
    synthesis(soluble, 0 * U / T, source="Optional SPRED3 supply. No Translation makes it."),
    degradation(soluble, 0.05 / T, source="Assume 20 T lifetime of soluble SPRED3."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
