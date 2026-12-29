"""SMURF2-extended ubiquitin chains send cytosolic SMAD2 to shared proteasomes.

Reactome R-HSA-2176452 (release 99, BlackBoxEvent, cytosol): Ub-SMAD2
is lost to the proteasome after R-HSA-173542. PMID 11158580 reports
Smurf2-dependent SMAD2 ubiquitination and proteasome-dependent loss in
transfected cells, needing more Smurf2 than SMAD1 does. PMID 22045334
found unchanged Smad2 protein in Smurf2-null mouse cells and multiple
monoubiquitination of Smad3, so net SMAD2 loss is conditional.

Represent that conflict by form. The singly tagged SMAD2 made in
l09_smurf2_smad2 is not degraded here. Only a chain extended again by
cytosolic SMURF2 is delivered. PMID 10619848 (purified 26S proteasome,
Lys48 chains) gives four ubiquitins as the minimum efficient signal.
That number is borrowed. No rate was measured for SMAD2.

Cytosolic SMURF2 is absent unless its export is enabled in the owner,
so this route is silent by default. Compare, as SMURF2 export varies,
free SMAD2 left for TGFBR1 in l10_tgfbr1, free proteasome capacity
left for other clients, and free ubiquitin returned to UBA1 charging.
Implemented without execution. Illustrative, not a prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_pex5l_tag import e2
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_smurf2_smad2 import ligase, tagged
from runs.contributions.l09_turnover import free
from runs.contributions.l09_uba1 import charged
from runs.contributions.l09_uba6 import ubiquitin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ChainExtension(Component):
    source = (
        "PMID 11158580 and 10619848. Assume SMURF2 revisits the "
        "tagged client and adds three more ubiquitins from charged "
        "UBE2D, giving four in all. Pool the three HECT rounds in "
        "one event limited by the first, at an assumed 1/(U² T) "
        "as for the l09_spop tagging scale. SMURF2 is read as a "
        "retained catalyst and is not held in a complex. Discharged "
        "E2 returns to the free UBE2D pool. Replaceable."
    )
    tagged: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    competent: Stock = reads_amount(U)
    extension = parameter(1 / (U * U * T), nonnegative=True)
    extend = cycle(rate=extension * tagged * ligase * donor,
                   per_cycle=[move(1, tagged, competent), move(3, donor, spent)],
                   publish_extent=True)


class ChainDelivery(Delivery):
    source = (
        "R-HSA-2176452. Borrow the shared 0.5/(U T) encounter of "
        "tagged clients with free cytosolic proteasome capacity."
    )


class RecyclingProcess(Component):
    source = (
        "R-HSA-2176452. Borrow the 0.75/T completion of "
        "l09_turnover.Process, with unfolding and its ATP cost "
        "pooled as there. Assume proteasomal deubiquitination "
        "returns all four ubiquitins to the free pool and frees "
        "the slot. Peptides are counted in parent equivalents."
    )
    bound: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    products: Stock = reads_amount(U)
    ub: Stock = reads_amount(U)
    completion = parameter(0.75 / T, nonnegative=True)
    release = cycle(rate=completion * bound,
                    per_cycle=[spend(1, bound), form(1, free), form(1, products), form(4, ub)],
                    publish_extent=True)


competent, busy, products = states = tuple(cell.stock(cytosol, name, U) for name in (
    "ub4_unphosphorylated_smad2", "proteasome_ub4_smad2", "unphosphorylated_smad2_peptide_equivalents",
))
parts: tuple[Component, ...] = (
    ChainExtension(tagged=tagged, ligase=ligase, donor=charged, spent=e2,
                   competent=competent).named("l09b_smurf2_smad2_extension"),
    ChainDelivery(extracted=competent, available=free, occupied=busy).named("l09b_deliver_ub4_smad2"),
    RecyclingProcess(bound=busy, free=free, products=products,
                     ub=ubiquitin).named("l09b_process_ub4_smad2"),
)
# Tagged holds one SMAD2 and one ubiquitin. Competent and busy hold one
# SMAD2 and four. Busy also withholds one proteasome slot. Charged UBE2D
# and free proteasome capacity keep their published policies. Each new
# state here has a single exit.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
