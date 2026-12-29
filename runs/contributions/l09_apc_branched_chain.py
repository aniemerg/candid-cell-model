"""GP-Q96DE5-0031145. APC/C branches a K11 block onto the tagged cyclin chain.

PMID 29033132 (Yau et al. 2017, read at PMC5669814) detects endogenous
K11/K48-branched chains with a bispecific antibody. During mitosis they
come from the APC/C: UBE2C or UBE2D initiates a chain, and the K11- and
APC/C-specific UBE2S branches blocks of about six or seven K11-linked
subunits off it, in reactions needing comparable UBE2C and UBE2S. Cyclin
A, securin and CDC20 Lys490 carry such chains in cells. The paper's point
is what the branch does: branched chains "ensure rapid substrate delivery
to the proteasome", through higher affinity of proteasome and p97/VCP
receptors, which the authors attribute to a raised local density of
proteolytic chain rather than to reading the branch point itself. APC16
appears in the paper as part of the APC/C, not as a separate activity.

l09_fzr1 builds a four-ubiquitin chain on late cyclin B, one UBE2C
transfer then three UBE2S transfers, and treats it as one homotypic tag
delivered at the default 0.5/(U T) proteasome encounter. The topology and
the priority it brings were missing. The tagged cohort now has a second
fate: the same APC/C-FZR1 holds it while one more charged UBE2S adds a
branch, giving a K11/K48-branched cyclin B that reaches a free proteasome
slot faster. Processing returns five ubiquitins to the UBA1 pool, the slot
to l09_turnover and the ligase and discharged UBE2S to l09_fzr1.

The reused parts make APC16 matter here. Branching needs assembled
APC/C-FZR1, and APC16 enters it through l09_anapc16, l09_cdc16 and
l09_cdc27. Branching also competes with tagging of Aurora A and displaced
CDC20 for free APC/C and charged UBE2S, and the faster route takes slots
from every other proteasome client while a mitotic pulse lasts.

FZR1 starts at zero and no APC/C-FZR1 forms without it, so the default
cell is unchanged. With an FZR1 pulse, compare tagged and branched cyclin
B, free slots, FEM1A client processing and recovered ubiquitin at equal
UBE2S. Count each held or branched unit as one cyclin, one APC/C and its
ubiquitins. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l09_turnover as p
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fzr1 import (
    APC11Extension, active, charged_s, tagged, ube2s,
)
from runs.contributions.l09_uba1 import ubiquitin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BranchFormation(APC11Extension):
    source = (
        "PMID 29033132 and the Meyer and Rape work it builds on, for UBE2S "
        "branching a K11 block off a chain another E2 started. Reuse the "
        "l09_fzr1 APC11 extension equation unchanged, 1/(U T) capture and "
        "transfer and 2 T abortive binding. One transfer stands for the "
        "whole branch: the measured block is about six or seven K11-linked "
        "subunits, so this undercounts the ubiquitin a branch spends. "
        "Whether the four-ubiquitin cohort is the right acceptor, and where "
        "on it the branch sits, is not resolved."
    )


class PriorityDelivery(Delivery):
    source = (
        "PMID 29033132 reports higher affinity of proteasome and p97/VCP "
        "receptors for branched chains and faster clearance, with no rate. "
        "Assume fivefold the 0.5/(U T) encounter of l09_erad, which is a "
        "placeholder for the size of the effect; at the same 0.5/(U T) the "
        "branch would only cost ubiquitin. p97/VCP extraction and the "
        "UBQLN shuttles the paper implicates are not represented, so this "
        "one coefficient absorbs them."
    )


class BranchedRecovery(Component):
    source = (
        "Follow l09_fzr1 CyclinRecovery: processing completes at 0.75/T as "
        "in l09_turnover and all ubiquitin is reusable. Five here, the four "
        "of the original chain plus the one counted for the branch."
    )
    bound: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    products: Stock = reads_amount(U)
    ub: Stock = reads_amount(U)
    completion = parameter(0.75 / T, nonnegative=True)
    release = cycle(rate=completion * bound,
                    per_cycle=[spend(1, bound), form(1, free), form(1, products), form(5, ub)],
                    publish_extent=True)


held, branched, occupied, products = states = tuple(cell.stock(cytosol, key, U) for key in (
    "apc11_tagged_cyclin_b", "k11_k48_branched_cyclin_b",
    "proteasome_branched_cyclin_b", "branched_cyclin_b_peptide_equivalents",
))
# The tagged cohort now has two fates, so its policy is added in its owner
# l09_fzr1. Free APC/C, charged and idle UBE2S, free ubiquitin and proteasome
# slots keep the policies they already have.
parts: tuple[Component, ...] = (
    BranchFormation(apc=active, current=tagged, held=held, product=branched,
                    charged=charged_s, idle=ube2s).named("l09_apc_cyclin_b_branch"),
    PriorityDelivery(extracted=branched, available=p.free, occupied=occupied,
                     encounter=2.5 / (U * T)).named("l09_branched_cyclin_b_delivery"),
    BranchedRecovery(bound=occupied, free=p.free, products=products,
                     ub=ubiquitin).named("l09_branched_cyclin_b_processing"),
    p.Access(pool=held).named("l09_apc11_tagged_cyclin_b_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
