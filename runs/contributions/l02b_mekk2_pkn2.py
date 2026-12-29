"""MEKK2 docked on PKN2 activates it, and that is MEKK2 not relaying to
MKK7, which is the bifurcation the record is named for.

A resolved identity, first. The signed edge reads MAP3K2 to PROK2,
prokineticin-2, a secreted peptide, with one citation. The citation,
PMID 10818102 (Sun 2000 J Biol Chem 275:24421), is titled "MEK kinase 2
binds and activates protein kinase C-related kinase 2. Bifurcation of
kinase regulatory pathways at the level of an MAPK kinase kinase", and
its subject is PRK2, the old name for PKN2. The edge is a symbol
collision between PRK2 and PROK2, and nothing in the record concerns
prokineticin or angiogenesis. So PROK2 is not declared and no secreted
peptide is invented; what is built is the mechanism the record actually
reports, between MAP3K2 and PKN2, both of which this cell already
carries.

Measured, PMID 10818102 (yeast two-hybrid, co-immunoprecipitation in
cells, and in vitro activation with purified recombinant protein):
PRK2 binds MEKK2 through residues 637-660, a region distinct from the
sites where PRK2 binds RhoA and Nck; the closely related PRK1 has a
divergent sequence there and does not bind; MEKK2 activates PRK2 both
in cells and in vitro; and that activation is independent of MEKK2's
control of the JNK pathway, so MEKK2 signals along two branches.

What is new. runs.contributions.l06_map3k2 relays MEKK2 to MKK7 and
JNK, runs.contributions.l01_pkn2_cdk10 carries unmarked PKN2 with its
allocation and runs.contributions.l10_pkn2_akt activates it through
PDPK1 and has it complete AKT1 Thr308. The two were unconnected, so the
record's second branch was missing and the competition between branches
with it.

What changes over time: active MEKK2 docks reversibly on unmarked PKN2
and then activates it, spending one ATP, releasing the MEKK2 and
putting the PKN2 into the active pool.

What another component sees, by stock:

* runs.contributions.l06_map3k2 owns the active MEKK2 pool and its
  allocation. A MEKK2 docked here is one not docking MKK7 there, so
  this lowers the activated MKK7 and the JNK arm that module follows.
  That is the bifurcation in the record's own title, and it appears
  here as a shared, allocated kinase pool rather than as an assertion.
  MEKK2 is returned on release and on activation, so it is a catalyst.
* runs.contributions.l01_pkn2_cdk10 owns unmarked PKN2 and its
  allocation. This is a second claim on it beside the CDK10 route, so
  the two compete, and PKN2 held by MEKK2 is unavailable to either
  until it is released or activated.
* runs.contributions.l10_pkn2_akt owns the active PKN2 pool and reads it
  to complete AKT1 Thr308. It gains a second source beside PDPK1, so
  more MEKK2 means more active PKN2 and more AKT1. That is the
  downstream partner change the assignment asks for.
* ATP and ADP stay with runs.contributions.l10_exchange and its policy.

What this does not resolve. The record does not say which residue MEKK2
phosphorylates, so the activation is routed into the one active PKN2
species l10_pkn2_akt declares rather than into a second active form;
what that absorbs is whether the MEKK2 route marks the same Thr816 turn
motif PDPK1 uses or a different site, and therefore whether the two
routes are additive or redundant. The record's mapping of the contact
to PRK2 residues 637-660, distinct from the RhoA and Nck sites, is
represented only as a separate docked state and not as exclusion of
those partners: this cell reads the RhoA signal in l01_pkn2_cdk10
without consuming it, so there is nothing to exclude it from. PRK1,
which the record shows does not bind, is not in the cell, so the
specificity is noted rather than modelled.

Conditional on the relevant state: nothing runs without active MEKK2
and unmarked PKN2, both zero by default, so the reference cell is
unchanged.

Suggested comparison, once runs are enabled again: at fixed unmarked
PKN2, vary active MEKK2 with MKK7 present and absent, and read the
docked complex, active PKN2, AKT1 Thr308 completion and activated MKK7
together, so the split of one kinase between two branches is visible.
Borrowed context, not used to set a rate: MAP3K2 at 2.11e+04 total
copies per primary human hepatocyte (Niu 2022, PMID 35579278, EV2 Tab3
row 10261), a tissue chosen for neither branch and not mapped to U.
l06_map3k2 owns MEKK2 supply and loss, so none is added here.

Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_pkn2_cdk10 import substrate as unmarked_pkn2
from runs.contributions.l06_map3k2 import kinase as mekk2
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_pkn2_akt import ready as active_pkn2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Mekk2Pkn2Branch(Component):
    """MEKK2 docks on PKN2 residues 637-660 and activates it."""

    source = (
        "Measured, PMID 10818102: PRK2, now PKN2, binds MEKK2 through "
        "residues 637-660, a region distinct from its RhoA and Nck "
        "sites; MEKK2 and PRK2 co-immunoprecipitate; MEKK2 activates "
        "PRK2 in cells and in vitro with purified recombinant protein; "
        "and the activation is independent of MEKK2's control of the "
        "JNK pathway. Direction, contact region and independence only: "
        "the work reports no affinity, no rate and no stoichiometry, "
        "so none is taken. Assumed: one PKN2 per MEKK2. Borrowed: the "
        "1/(U T) docking and 0.5/T escape of l06_map3k2's own MKK7 "
        "relay, so the two branches take MEKK2 on identical assumed "
        "terms and any split between them comes from substrate supply "
        "rather than from an affinity nobody measured. Borrowed: the "
        "0.5/(U T) per-substrate completion at unit ATP from the same "
        "relay, with one ATP here rather than its two, because one "
        "activating transfer is all the record supports; the phosphate "
        "is retained on the active kinase, so none is released. The "
        "MEKK2 is retained through every activation, as it is there."
    )
    relay: Stock = reads_amount(U)
    target: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    activated: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    activity = parameter(0.5 / (U * T), nonnegative=True)
    dock = cycle(
        rate=bind * relay * target,
        per_cycle=[move(1, relay, docked), spend(1, target)],
        publish_extent=True,
    )
    detach = cycle(
        rate=off * docked,
        per_cycle=[move(1, docked, relay), form(1, target)],
    )
    activate = cycle(
        rate=activity * docked * atp,
        per_cycle=[move(1, docked, relay), form(1, activated), move(1, atp, adp)],
        publish_extent=True,
    )


# Owned here: the docked complex only. Active MEKK2 stays with
# l06_map3k2 and its allocation, unmarked PKN2 with l01_pkn2_cdk10 and
# its allocation, active PKN2 with l10_pkn2_akt, ATP with l10_exchange.
# No synthesis or degradation is declared: l06_map3k2 owns MEKK2's
# supply and loss, l10_pkn2_akt notes that active PKN2 has one spender
# of its own, and a complex whose two partners are owned elsewhere
# should not carry a third loss term. Zero is a stated starting
# condition, not an unknown.
docked = cell.stock(cytosol, "mekk2_pkn2", U)
parts: tuple[Component, ...] = (
    # The docked complex is drawn on by both escape and activation, so
    # it gets the one ceiling of its owner.
    Access(pool=docked).named("l02b_mekk2_pkn2_access"),
    Mekk2Pkn2Branch(relay=mekk2, target=unmarked_pkn2, docked=docked, activated=active_pkn2,
                    atp=atp_c, adp=adp_c).named("l02b_mekk2_pkn2_branch"),
)
# One MEKK2 is counted across the active pool, this docked complex and
# the MKK7 assemblies of l06_map3k2; one PKN2 across unmarked, docked
# and the active pool of l10_pkn2_akt.
start: dict[Stock, Quantity] = {docked: 0 * U}
