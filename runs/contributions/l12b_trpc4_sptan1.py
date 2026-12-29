"""Spectrin-dependent insertion of a TRPC4 reserve into the surface pool.

UPB-Q13813-Q9UBN4 (UniProtKB 2026_04, Q9UBN4 SUBUNIT). PMID 18048348
(Odell 2008, J Biol Chem 283:4395; two-hybrid, pull-down,
co-immunoprecipitation and siRNA; the cell line is not named in the
abstract). Residues 730-758 of human TRPC4 are critical for binding
alphaII-spectrin. Exocytotic insertion of TRPC4 after EGF is
accompanied by dissociation from alphaII-spectrin. Depleting
alphaII-spectrin reduces basal surface TRPC4 and prevents the
EGF-enhanced insertion. A variant lacking the binding region fails
to undergo EGF-induced insertion and activation.

Consequence followed here. A spectrin-held internal reserve of TRPC4
tetramers is inserted into the surface pool of l08_trpc4, slowly at
rest and faster with EGF-occupied EGFR dimers of l09_egf. Insertion
needs spectrin and leaves it, so the step saturates in the lateral
alphaII:betaII spectrin sites of l01_ank3_spectrin and stops without
them. More surface channel raises receptor-operated calcium and
sodium entry, which PLC delta1 and the sodium pump already read.

Spectrin is read and not held. This limit is valid while spectrin is
in large excess over the channel, which absorbs one spectrin contact
per reserve tetramer and any competition with ankyrin. The relay
from EGFR to the channel (a Src family kinase in the same group's
earlier work, not re-read here) is lumped into the EGF term.

Reconcile locations: TRPC4 is in the plasma membrane and spectrin in
the cortical cytoskeleton beneath it. SPTAN1 hepatocyte half-lives
(85.983 and 80.167 h, PMID 29449567 Data 2 row 4573) add no loss.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l01_ank3_spectrin import sites
from runs.contributions.l08_trpc4 import active
from runs.contributions.l09_egf import pair
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SpectrinGatedInsertion(Component):
    source = (
        "PMID 18048348, directions only. No rate, fold change or "
        "affinity is taken. Assumed: 0.05/T basal and a further "
        "0.5/T EGF-saturated insertion, 1 U midpoints for spectrin "
        "sites and for EGF:EGFR dimers. Retrieval of surface channel "
        "into the reserve is off by default so existing TRPC4 "
        "scenarios without spectrin keep their surface pool. Set it "
        "to cycle channels. The reserve has no loss of its own. "
        "Channel loss stays with l08_trpc4 at the surface."
    )
    surface: Stock = reads_amount(U)
    reserve: Stock = reads_amount(U)
    lattice: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    retrieval = parameter(0 / T, nonnegative=True)
    basal = parameter(0.05 / T, nonnegative=True)
    stimulated = parameter(0.5 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    midpoint = parameter(1 * U, within=(0.001, 1000))
    retrieve = flow(source=surface, target=reserve, rate=retrieval * surface)
    insert = flow(
        source=reserve, target=surface,
        rate=(basal + stimulated * signal / (midpoint + signal)) * reserve * lattice / (half + lattice),
        publish_total=True,
    )


reserve = cell.stock(cytosol, "spectrin_held_trpc4_tetramer", U)
# Surface TRPC4 has its policy in l08_trpc4. The reserve is drawn by
# this component alone. Spectrin sites and EGFR dimers are only read.
parts: tuple[Component, ...] = (
    SpectrinGatedInsertion(surface=active, reserve=reserve, lattice=sites,
                           signal=pair).named("l12b_trpc4_spectrin_insertion"),
)
# Compare surface TRPC4 and receptor-operated calcium entry at equal
# reserve and Gi2 as spectrin sites or EGF vary. Surface plus reserve is
# the channel total until surface loss. A closed reserve pulse, absent
# by default.
start: dict[Stock, Quantity] = {reserve: 0 * U}
