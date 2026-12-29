"""Q8TB45. PMID 22017877 Fig 2 supports a mitogen-responsive
DEPTOR degron. Select the mTORC1 priming route. Assume the two
candidate priming sites S293/S299 precede CK1alpha transfer to
S286/S287/S291. Use only the accessible pool from l06_bp1_priming.
The assumed loss of inhibition on priming represents sequestration
into the degradation route. Compare 4E-BP1 priming and PER1 sorting
with the same DEPTOR pulse and mitogen permission zero or one.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l06_bp1_priming import deptor
from runs.contributions.l06_gator import active as mtor
from runs.contributions.l09_btrc import PerRecognition, active, donor
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_turnover import Access, Process, free
from runs.contributions.l12_apc_axin import ck1, atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DeptorCommitment(Component):
    source = (
        "Lump transfer within each group with one limiting ATP "
        "encounter. Borrow 1 T per transfer at unit kinase and ATP "
        "from CTNNB1. Assume a supplied mitogenic window, with "
        "permission off in the baseline nutrient-only scenario. "
        "No dephosphorylation in this short pulse."
    )
    substrate: Stock = reads_amount(U)
    primer: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    writer: Stock = reads_amount(U)
    degron: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    permission = parameter(0, within=(0, 1))
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    prime = cycle(rate=0.5 * permission * transfer * primer * substrate * atp,
                  per_cycle=[move(1, substrate, primed), move(2, atp, adp)])
    write = cycle(rate=(1 / 3) * transfer * writer * primed * atp,
                  per_cycle=[move(1, primed, degron), move(3, atp, adp)])


primed, degron, bound, tagged, busy, products = (
    cell.stock(cytosol, name, U) for name in (
        "primed_deptor", "five_site_deptor", "btrc_deptor",
        "tagged_deptor", "proteasome_deptor", "deptor_peptide_equivalents",
    )
)
# Two phosphates on primed and five on each later state. Count bound
# toward SCF and busy toward proteasome capacity. Hepatocyte totals
# cannot specify accessible lysosome-associated DEPTOR for this pulse.
route = DeptorCommitment(substrate=deptor, primer=mtor, primed=primed, writer=ck1,
                         degron=degron, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (
    route,
    PerRecognition(ligase=active, client=degron, bound=bound, package=donor,
                   tagged=tagged).named("recognize_deptor"),
    Access(pool=bound).named("bound_deptor_access"),
    Delivery(extracted=tagged, available=free, occupied=busy).named("deliver_deptor"),
    Process(bound=busy, free=free, products=products).named("process_deptor"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (primed, degron, bound, tagged, busy, products)}
