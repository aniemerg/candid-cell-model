"""P17655. ERK marks m-calpain at Ser50 and it cuts talin without calcium.

What the cited records support, and what they do not. The signed CAPN2
to MAPT edge comes with two records and neither carries it: PMID
14993287 (Glading et al., Mol Cell Biol 2004;24:2499-2512) is about m-
calpain activation and never mentions tau, and PMID 25969760 (Ferreira,
ISRN Biochem 2012:728571) is a review of calpain dysregulation in
Alzheimer's disease with no tau cleavage data and a disease framing this
cell does not model. So no MAPT cleavage is implemented here: whether
m-calpain cuts the free tau of l07_mark1 is unknown in this cell, not
zero, and a signed edge alone cannot establish the contact, the context
or a rate. What PMID 14993287 does establish is the step upstream, and
it applies directly to the calpain substrate the evidence line itself
points at, the talin1 head and rod of l01_talin_head.

The step. Glading et al. report that extracellular signal-regulated
kinase phosphorylates m-calpain directly at serine 50, in vitro and in
vivo, and that epidermal growth factor activates m-calpain without any
rise in intracellular calcium, in calcium-free medium and with calcium
chelators present, whereas activation in vitro otherwise needs
near-millimolar calcium. This cell activates m-calpain only through the
squared calcium gate of l09_calpain, so the growth-factor arm has no
path. Here active ERK1 from l06_mapk3 marks resting m-calpain at Ser50,
and the marked protease cleaves talin1 at the head/rod site alongside
the calcium-gated form.

What changes for a downstream partner. More talin1_head and talin1_rod
form at a given calcium, and the intact talin of l12_krit1 that both
routes share falls, so the KRIT1 route and the actin-linked beta1
engagement that depends on intact talin see less of it. The marked
protease is a second enzyme species on the same substrate, not a second
copy of the cut: it reuses TalinCleavage from l09_calpain unchanged, so
both species obey one rate law, and the talin pool keeps its single
policy in l09_calpain. ERK1 is read, not consumed, so the kinase is
retained and keeps marking; each mark spends one ATP and the reset
returns one free phosphate.

Values. Measured in the source: the Ser50 site, the directness of the
ERK contact, and the calcium independence of EGF-driven activation. Not
in it: any rate, the stoichiometry beyond one site, the fraction of
cellular m-calpain marked, or the phosphatase. Borrowed: the
0.5/(U^2 T) kinase transfer and the single-site bookkeeping of
ERK2Turnover in l10_dusp7, used here for one site instead of two, and
TalinCleavage's own 1/(U T) activity. Assumed: an effective 0.5/T
dephosphorylation standing for an unidentified phosphatase, which is
what keeps the marked pool finite, and that the marked form cleaves
talin with the same activity as the calcium-gated form, since the paper
reports activation rather than a changed kcat. The hepatocyte total of
1.1e+05 copies/cell for P17655 (PMID 35579278 EV2 Tab3 row 3656) is not
converted: it is a whole-cell count in a tissue with no mapping to the
0.25 U resting cohort l09_calpain starts from, and it says nothing about
the marked fraction.

Implemented and parse-checked only; not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l06_mapk3 import active as erk1
from runs.contributions.l09_calpain import TalinCleavage, head, inactive, rod
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_krit1 import talin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Ser50Marking(Component):
    """ERK1 phosphorylating resting m-calpain at Ser50, and the reset.

    Borrow the 0.5/(U^2 T) transfer of ERK2Turnover in l10_dusp7 for
    one site rather than two, and assume a 0.5/T effective reset for an
    unidentified phosphatase. The marked protease needs no calcium, the
    point of PMID 14993287; it bypasses the squared calcium gate of
    l09_calpain rather than changing it, and the two activated species
    are summed only through their shared substrate.
    """
    kinase: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    transfer = parameter(0.5 / (U * U * T), nonnegative=True)
    hydrolysis = parameter(0.5 / T, nonnegative=True)
    write = cycle(rate=transfer * kinase * resting * atp,
                  per_cycle=[move(1, resting, marked), move(1, atp, adp)], publish_extent=True)
    reset = cycle(rate=hydrolysis * marked,
                  per_cycle=[move(1, marked, resting), form(1, pi)], publish_extent=True)


class MarkedTalinCleavage(TalinCleavage):
    source = (
        "PMID 14993287 reports activation, not a changed catalytic rate, "
        "so reuse the l09_calpain head/rod cut and its 1/(U T) activity "
        "unchanged for the Ser50-marked species. Same single cut site, "
        "same protected prebound beta1 contacts, same lumped calpastatin."
    )


marked = cell.stock(cytosol, "ser50p_m_calpain", U)
parts: tuple[Component, ...] = (
    Ser50Marking(kinase=erk1, resting=inactive, marked=marked, atp=atp_c, adp=adp_c,
                 pi=phosphate_c).named("l12_capn2_ser50_marking"),
    MarkedTalinCleavage(enzyme=marked, intact=talin, head=head,
                        rod=rod).named("l12_capn2_ser50_talin_cut"),
    Access(pool=marked).named("l12_ser50p_calpain_access"),
)
# resting_m_calpain keeps its one policy, calpain_access in l09_calpain,
# and intact talin keeps talin_access there; neither is duplicated.
# The marked pool counts toward the m-calpain total alongside the
# resting and calcium-activated forms, and carries one phosphate.
# Compare talin head formation and intact talin across active ERK1 at
# fixed calcium, then across calcium at fixed ERK1.
start: dict[Stock, Quantity] = {marked: 0 * U}
