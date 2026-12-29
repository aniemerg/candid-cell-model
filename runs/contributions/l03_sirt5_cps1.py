"""RH-47668. Succinyl-CoA marks CPS1 and matrix SIRT5 takes the mark off.

The curated human catalytic activity of SIRT5 (UniProt Q9NXA8,
RHEA:47668, PMIDs 22076378 and 29180469) is N(6)-succinyl-L-lysyl-
[protein] plus NAD+ and water giving 2''-O-succinyl-ADP-D-ribose,
nicotinamide and the free lysine, and it places SIRT5 in the matrix
among other compartments. PMID 23978077 (Pacella-Ince 2014, abstract
read; human granulosa and cumulus cells) measured desuccinylation
activity in those cells, names CPS1 a target of SIRT5, and ties lower
SIRT5 to accumulated ammonium, which it ascribes to altered CPS1
activity.

l03_sirt5 keeps only the cytosolic demalonylation of GAPDH, so the
matrix activity named in the reaction was absent, and l03_cps1 ran one
active CPS1 pool that no modification touched. Here matrix succinyl-CoA
of l10_propionyl succinylates free CPS1 without an enzyme, which is how
this mark is thought to arise, and matrix SIRT5 removes it with one
NAD+, releasing nicotinamide into the pool of l05_sirt4 and one
succinyl-ADP-ribose. A succinylated enzyme makes no carbamoyl
phosphate.

Another component sees the urea cycle entry step answer to two things
at once. Succinyl-CoA from propionate, the branched-chain amino acids
and OGDH now lowers CPS1 and so lowers carbamoyl phosphate for OTC,
citrulline and ammonium clearance, while matrix NAD+ and SIRT5 restore
it, which ties nitrogen disposal to the same NAD+ that complex I and
the dehydrogenases turn over. Occupied CPS1 holding carbamate is left
alone, as l03_cps1 protects it from its own loss.

Rates. No rate is taken from either paper. Non-enzymatic succinylation
is assumed at 0.01/(U T), a hundredth of the dilute transfer scale used
elsewhere in the matrix, and desuccinylation at the 1/(U T) with a 1 U
NAD+ midpoint that l03_sirt3 uses for SIRT3 on ACSS1. The resting
balance leaves about 9% of CPS1 marked at 1 U succinyl-CoA, 1 U SIRT5
and saturating NAD+. Whether the mark blocks catalysis completely is
not established; full blockade is the limiting case chosen here.
Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_cps1 import active
from runs.contributions.l03_oxidation import nad
from runs.contributions.l03_pdk4 import coa
from runs.contributions.l05_sirt4 import nam
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_propionyl import succinyl
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SuccinylMark(Component):
    source = (
        "Non-enzymatic transfer from succinyl-CoA, the accepted origin "
        "of this mark, at an assumed 0.01/(U T). One mark per enzyme "
        "unit and complete loss of activity while marked. Free CoA is "
        "returned, so the thioester is accounted for."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    rate_constant = parameter(0.01 / (U * T), nonnegative=True)
    mark = cycle(rate=rate_constant * enzyme * donor,
                 per_cycle=[move(1, enzyme, marked), move(1, donor, free)], publish_extent=True)


class Desuccinylation(Component):
    source = (
        "RHEA:47668 stoichiometry: one NAD+ and water per mark, giving "
        "nicotinamide and 2''-O-succinyl-ADP-ribose. Borrow the 1/(U T) "
        "turnover and 1 U NAD+ midpoint of SIRT3 on ACSS1 in l03_sirt3. "
        "Water is buffered. The succinyl group leaves on the ribose, so "
        "no free succinate is formed here."
    )
    enzyme: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    restored: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    nicotinamide: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    restore = cycle(
        rate=activity * enzyme * marked * donor / (half + donor),
        per_cycle=[move(1, marked, restored), spend(1, donor),
                   form(1, nicotinamide), form(1, product)],
        publish_extent=True,
    )


sirt5, marked, ribose = (
    cell.stock(matrix, name, U) for name in
    ("matrix_active_sirt5", "succinylated_cps1", "succinyl_adp_ribose")
)
parts: tuple[Component, ...] = (
    SuccinylMark(enzyme=active, donor=succinyl, marked=marked,
                 free=coa).named("l03_cps1_succinylation"),
    Desuccinylation(enzyme=sirt5, marked=marked, restored=active, donor=nad,
                    nicotinamide=nam, product=ribose).named("l03_sirt5_cps1_desuccinylation"),
    Access(pool=marked).named("l03_succinylated_cps1_access"),
    synthesis(sirt5, 0.1 * U / T, source="Assume balanced matrix delivery at 1 U, as for SIRT3."),
    degradation(sirt5, 0.1 / T, source="Borrow the SIRT4 mean lifetime of 10 T used for SIRT3."),
)
# Free CPS1 keeps its policy and loss in l03_cps1, succinyl-CoA its own
# in l10_propionyl and matrix NAD+ in l03_oxidation. Illustrative: raise
# propionyl-CoA and compare citrulline with matrix NAD+ held constant,
# then repeat with SIRT5 absent.
start: dict[Stock, Quantity] = {sirt5: 1 * U, marked: 0 * U, ribose: 0 * U}
