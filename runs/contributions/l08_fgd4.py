"""Q96M96 FGD4 (frabin) holds CDC42 while it exchanges, and only CDC42.

PMID 10464238 (Umikawa 1999, rat frabin): the DH and first PH
domains stimulate nucleotide exchange on Cdc42 but not on RhoA or
Rac1. The actin-binding domain puts frabin on the actin
cytoskeleton and is needed for microspikes, but not for the
Cdc42-dependent JNK response. So exchange does not require actin
binding. The entry's own reference concerns a pathogen and is not
used here.

The recruited partner is CDC42-GDP. Capture displaces GDP and one
nucleotide-free CDC42 stays on one FGD4 until GTP loads. CDC42-GTP
then feeds the Arp2/3 branch, Par and PAK routes that read the
l11_fgd5 pool, and CdGAP in l01_cdgap resets it. RAC1 is left to
its own exchangers. With little free GTP the held form
persists and withdraws both FGD4 and CDC42.

The actin-bound cohort is not separated. Microspike geometry is
outside this inventory, and both cohorts exchange. Mathieson et
al. (PMID 29449567) measured FGD4 half-lives of 36.8 and 35.5 h in
non-dividing primary human hepatocytes, so it is present there
and long lived. No hours-to-T mapping exists here. The loss below
matches FGD5 for comparison and is not that measurement.

Compare CDC42-GTP and Arp2/3 recruitment at equal CDC42-GDP with
and without FGD4. Total CDC42 adds the held form. Each exchange
turns one free GTP into one free GDP. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gdp, gtp
from runs.contributions.l11_fgd5 import gdp as cdc42_off, gtp as cdc42_on
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class FrabinExchange(Component):
    source = (
        "PMID 10464238 for Cdc42 selectivity. No rate constant is "
        "transferred. Borrow the l12_dock9 two-stage form with 2/(U T) "
        "capture and loading, comparable to FGD5 overall. Assume no "
        "GDP rebinding and a held GEF protected from loss. The GEF "
        "is retained. Phosphoinositide and actin targeting are "
        "absorbed in the free amount."
    )
    gef: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    capture = parameter(2 / (U * T), nonnegative=True)
    loading = parameter(2 / (U * T), nonnegative=True)
    take = cycle(rate=capture * gef * resting,
                 per_cycle=[move(1, resting, held), spend(1, gef), form(1, released)])
    load = cycle(rate=loading * held * donor,
                 per_cycle=[move(1, held, active), spend(1, donor), form(1, gef)],
                 publish_extent=True)


free = cell.stock(cytosol, "free_fgd4", U)
held = cell.stock(cytosol, "fgd4_nucleotide_free_cdc42", U)
parts: tuple[Component, ...] = (
    FrabinExchange(gef=free, resting=cdc42_off, held=held, active=cdc42_on,
                   donor=gtp, released=gdp).named("l08_fgd4_cdc42_exchange"),
    Access(pool=free).named("l08_fgd4_access"),
    # No FGD4 translation is modeled. The supply absorbs transcription,
    # translation and folding and balances loss at 0.2 U, an assumed
    # small standing amount beside the 1 U FGD5 reference.
    synthesis(free, 0.02 * U / T, source="Assumed supply balancing loss at 0.2 U free FGD4."),
    degradation(free, 0.1 / T, source="Match the FGD5 10 T lifetime. Not the measured hepatocyte half-life."),
)
start: dict[Stock, Quantity] = {free: 0.2 * U, held: 0 * U}
