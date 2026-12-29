"""R-HSA-5688837. ATXN3 strips the chain off self-ubiquitinated parkin.

The Reactome reaction has ATXN3 (P54252) deubiquitinate polyubiquitinated
PARK2. PMID 20940148 (Durcan et al. 2011, abstract read, in vitro and in
cells): the ataxin-3 and parkin interaction is direct, uses several
domains and is greatly enhanced by parkin self-ubiquitination, and
ataxin-3 deubiquitinates parkin directly. The polyQ-expanded mutant is
more active, which is disease and is left out. PMID 18599482 (Winborn et
al. 2008, abstract read, purified protein): ataxin-3 binds K48- and
K63-linked chains, cleaves K63 linkages preferentially, is still more
active on mixed-linkage chains, and its ubiquitin interaction motifs
restrict what the protease domain reaches.

The cell had soluble parkin in l03_pink1_ub, shared by the PINK1 patch,
BAG4 and BAG5 retention, PDCD2 escort and the DJ-1 aggregate route of
l09_prkn_aggregate, and it had ATXN3 in l01_atxn3 acting only on
polyubiquitinated Rheb. Parkin never modified itself, so there was
nothing for this reaction to reverse.

Here the armed parkin of l09_prkn_aggregate, which carries a charged
UBE2N-UBE2V1 pair, can put that ubiquitin on itself instead of on a
client. The self-ubiquitinated ligase then has two fates that compete.
ATXN3 cleaves the chain and returns the ligase to the shared soluble pool,
releasing the spent E2 pair at tagging and one chain equivalent at
cleavage; or a free proteasome slot takes it and it is gone. So raising
ATXN3 raises what the next consumers get, and the next consumers are every
reader of soluble parkin. Without ATXN3 the same material leaves through
the proteasome, which also costs slots that other clients want.

Released partners are accounted: the E2 pair returns to the idle pool of
l09_ube2v1 at self-tagging, the ligase to l03_pink1_ub free parkin on
rescue, and the slot to l09_turnover at processing. The chain equivalent
is counted separately and is not spendable ubiquitin, as in l01_atxn3,
because its length is unresolved. Linkage is not resolved either: the
K63 preference of the second paper is consistent with the UBE2N-UBE2V1
pair that arms parkin here, but nothing in the model distinguishes
linkages.

Parkin, the charged pair and ATXN3 all start at zero, so the default cell
is unchanged. Supply parkin with the charged pair and compare soluble
parkin, DJ-1 tagging and free slots across ATXN3 input. Count a
self-ubiquitinated ligase as one parkin and one ubiquitin. Implemented,
not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_atxn3 import editor
from runs.contributions.l03_pink1_ub import parkin
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_prkn_aggregate import armed
from runs.contributions.l09_turnover import Access, Process, free
from runs.contributions.l09_uchl3 import Deconjugation
from runs.contributions.l09_ube2v1 import idle
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SelfTagging(Component):
    source = (
        "PMID 20940148 reports parkin self-ubiquitination as the state that "
        "ataxin-3 prefers, with no rate. Borrow the 1/T linkage completion "
        "of l09_prkn_aggregate, so an armed ligase tags itself as fast as it "
        "finishes a client once captured, which is an assumption and makes "
        "self-tagging compete with capture of DJ-1 at matched abundance. "
        "One ubiquitin stands for the whole chain. Cis and trans tagging are "
        "not resolved, nor is the linkage."
    )
    armed: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    linkage = parameter(1 / T, nonnegative=True)
    self_tag = cycle(rate=linkage * armed,
                     per_cycle=[move(1, armed, marked), form(1, spent)], publish_extent=True)


class ParkinRescue(Deconjugation):
    source = (
        "R-HSA-5688837 and PMID 20940148 for the reaction. Reuse the 1/(U T) "
        "dilute cleavage of l09_uchl3, which l01_atxn3 also borrows for Rheb, "
        "so both ATXN3 routes run at one scale; no rate was reported for "
        "either. The enzyme is read as a catalyst in both, so the two "
        "substrates do not deplete it. The chain leaves as one equivalent "
        "outside the spendable ubiquitin pool."
    )


marked, chains, busy, products = states = tuple(cell.stock(cytosol, key, U) for key in (
    "polyub_parkin", "released_parkin_chain_equivalents",
    "proteasome_polyub_parkin", "parkin_peptide_equivalents",
))
# Soluble parkin, the armed state, the idle E2 pair, ATXN3 and the
# proteasome keep the declarations, supplies and policies of their files.
parts: tuple[Component, ...] = (
    SelfTagging(armed=armed, marked=marked, spent=idle).named("l09_parkin_self_tagging"),
    ParkinRescue(enzyme=editor, adduct=marked, peptide=parkin, free=chains).named("l09_atxn3_parkin_rescue"),
    Delivery(extracted=marked, available=free, occupied=busy).named("l09_deliver_polyub_parkin"),
    Process(bound=busy, free=free, products=products).named("l09_process_polyub_parkin"),
    Access(pool=marked).named("l09_polyub_parkin_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
