"""A peroxide-closed catalytic loop limits succinate semialdehyde oxidation.

Reactome R-HSA-888548 (release 99, mitochondrial matrix): ALDH5A1
(P51649) oxidizes succinate semialdehyde to succinate with NAD+.
l01_abat already runs that reaction. Its event reference PMID 19300440
(recombinant human enzyme, crystal structures and activity assays)
shows a redox switch: with peroxide the catalytic Cys340 pairs with
Cys342, the loop closes over the substrate and cofactor sites and
activity is lost. A reductant (dithiothreitol in the assay) reopens
it. No rate constant and no cellular reductant were reported.

Add that switch to the active enzyme of l01_abat. Matrix peroxide
from SOD2 closes it, one peroxide per disulfide. Assume matrix
thioredoxin 2 reopens it, because it is the protein-disulfide
reductant this matrix already tracks. Replaceable by GLRX2 with GSH.
Closed enzyme is counted as enzyme and retires like the open form.

PRDX3 takes peroxide twenty times faster here, so the switch bites
once PRDX3 is spent. Then semialdehyde stays for ABAT reversal and
the ADHFE1 exchange, and the shunt supplies less succinate and NADH.
Reopening competes with PRDX3 and MPST for reduced thioredoxin and
so for matrix NADPH through TXNRD2. Silent without a radical pulse.

Compare ALDH5A1 and ABAT extents, semialdehyde and matrix NADH at
equal GABA supply across superoxide inputs. Count ALDH5A1 in open and
closed stocks and one oxidizing equivalent per closed loop. Water
and protons buffered. Implemented without execution.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l01_abat import aldh, aldh_loss
from runs.contributions.l02_txnrd2 import oxidized as txn2_oxidized, peroxide, reduced as txn2_reduced
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class CatalyticLoopSwitch(Component):
    source = (
        "PMID 19300440 for the mechanism. Coefficients assumed. Closing "
        "0.05/(U T), twentyfold below the PRDX3 attack of l02_txnrd2, "
        "since an ordinary protein thiol is far slower than a "
        "peroxiredoxin. The true gap is larger and unscaled here. "
        "Reopening 0.5/(U T), borrowed from PRDX3 repair by TXN2."
    )
    opened: Stock = reads_amount(U)
    peroxide: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    reductant: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    attack = parameter(0.05 / (U * T), nonnegative=True)
    repair = parameter(0.5 / (U * T), nonnegative=True)
    close = cycle(rate=attack * opened * peroxide,
                  per_cycle=[move(1, opened, closed), spend(1, peroxide)], publish_extent=True)
    reopen = cycle(rate=repair * closed * reductant,
                   per_cycle=[move(1, closed, opened), move(1, reductant, spent)],
                   publish_extent=True)


closed = cell.stock(matrix, "aldh5a1_c340_c342_disulfide", U)
parts: tuple[Component, ...] = (
    CatalyticLoopSwitch(opened=aldh, peroxide=peroxide, closed=closed, reductant=txn2_reduced,
                        spent=txn2_oxidized).named("l09_aldh5a1_loop_switch"),
    degradation(closed, aldh_loss, source="Assume the closed form retires at the open form's rate."),
    Access(pool=closed).named("l09_aldh5a1_disulfide_access"),
)
start: dict[Stock, Quantity] = {closed: 0 * U}
