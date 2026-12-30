"""R-HSA-391266. A second kind of client for the chaperonin: the
sphingosine kinase competes with tubulin for CCT slots.

The cell already runs CCT. l02_folding owns the free chaperonin and
prefoldin pools with one access policy, l01_tubulin_prefoldin hands
nascent alpha and beta tubulin from prefoldin into a slot, and
l12_tubulin_cct turns the crank: capture, eight ATP exchanged for
eight ADP, then release with GTP, giving back a free slot and a
folded chain. Every client in the cell so far is a cytoskeletal
protein. Reactome places sphingosine kinase 1 among the CCT clients
on the strength of PMID 18775504, and that is what this file adds,
with the release step of the same pathway included so the slot comes
back rather than filling up.

Which free partner becomes limiting: the CCT slots. They are the one
pool that tubulin folding draws on, so a cohort of nascent SPHK1
takes slots from alpha and beta tubulin, and the tubulin that does
not get folded is tubulin that IFT74 and the microtubule routes do
not receive. Eight ATP per round are spent from the shared pool as
well. Which downstream reaction sees the change: the folded product
joins the active SPHK1 of l09_sphingosine, which phosphorylates
sphingosine to sphingosine 1-phosphate, the pool that the SPHKAP
hold of l05_sphkap, PLPP3 salvage and the S1P routes draw on. So
chaperonin capacity now sits upstream of sphingolipid signalling as
well as of the cytoskeleton, which is the comparison worth running:
give a nascent SPHK1 cohort at matched tubulin input and compare
folded tubulin, active SPHK1 and S1P.

Absorbed or unresolved: the client takes a slot directly, with no
prefoldin step, since prefoldin is reported for actin and tubulin and
the event names only the chaperonin; whether SPHK1 arrives through a
co-chaperone is left open. The tubulin round ends by binding GTP,
which is a property of tubulin rather than of the chaperonin, so that
term is dropped here and the release is nucleotide-free apart from
the eight phosphates. The eight ATP and the first-order ATP
dependence are the l12_tubulin_cct convention, not a measurement.
PMID 18775504 reports the association; no affinity, folding rate or
yield is taken from it, so the capture, exchange and release
constants are the ones that file borrows for its own clients. The
measured hepatocyte abundances of CCT2 through CCT6A, 4.2e5 to 6.5e5
copies per cell, and their 144 to 225 hour half-lives (PMID 35579278
EV2 Tab3 rows 4988, 4451, 4546, 4418, 4253; PMID 29449567 Data 2 rows
747 to 751) are of record: they say the subunits are present in
similar numbers, consistent with the single slot pool l02_folding
keeps, but they are not mapped to U or T and do not set the slot
count. Illustrative, not a prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_turnover import shared_draws
from runs.contributions.l02_folding import cct
from runs.contributions.l09_sphingosine import sk1
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ClientFoldingRound(Component):
    source = (
        "Reactome R-HSA-391266 and its release counterpart, with PMID "
        "18775504 for the association. Borrow the l12_tubulin_cct "
        "round: 1/(U T) capture of a nascent chain by a free slot, "
        "eight adenylates exchanged per closed slot with first-order "
        "ATP dependence standing for a rate-limiting exchange, and "
        "1/T release returning the slot and eight phosphates. The "
        "tubulin GTP step is left out as a property of that client. "
        "Water and protons buffered."
    )
    free: Stock = reads_amount(U)
    chain: Stock = reads_amount(U)
    waiting: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    folded: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    exchange = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=capture * free * chain,
                 per_cycle=[spend(1, free), spend(1, chain), form(1, waiting)],
                 publish_extent=True)
    load = cycle(rate=exchange * waiting * atp,
                 per_cycle=[spend(1, waiting), spend(8, atp), form(1, closed), form(8, adp)],
                 publish_extent=True)
    fold = cycle(rate=release * closed,
                 per_cycle=[spend(1, closed), form(1, free), form(1, folded), form(8, pi)],
                 publish_extent=True)


nascent, waiting, closed = (
    cell.stock(cytosol, "sphk1_" + label, U) for label in ("nascent", "cct", "cct_atp")
)
parts: tuple[Component, ...] = (
    ClientFoldingRound(free=cct, chain=nascent, waiting=waiting, closed=closed, folded=sk1,
                       atp=atp_c, adp=adp_c, pi=phosphate_c).named("l05_cct_sphk1_round"),
    # The slots keep the one policy of l02_folding and active SPHK1 the
    # one in l09_sphingosine; each state here has a single draw.
    synthesis(nascent, 0 * U / T, source=(
        "Optional cohort of newly made SPHK1 awaiting the chaperonin. "
        "The l09_sphingosine supply of active enzyme is unchanged and "
        "absorbs folding when this is off, so the default cell is as "
        "before."
    )),
    degradation(nascent, 0.1 / T, source=(
        "Assume a 10 T lifetime for an unfolded chain that misses a "
        "slot, shorter than the folded enzyme's."
    )),
)
start: dict[Stock, Quantity] = {nascent: 0 * U, waiting: 0 * U, closed: 0 * U}

parts = (*parts, *shared_draws(nascent))
