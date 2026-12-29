"""Q7RTX1 TAS1R1. Ribonucleotide lock on the umami receptor and Gi output.

l03_tas1r3 pairs TAS1R1 with TAS1R3, exports the pair and binds one
glutamate. l05_tas1r2 competes for TAS1R3. Both stop at occupancy and
leave out nucleotide enhancement. Add the two steps that belong to the
TAS1R1 chain.

PMID 11917125 (Li et al. 2002, human T1R1/T1R3 in a cell assay): the
glutamate response is enhanced by 5'-ribonucleotides. PMID 19104071
(Zhang et al. 2008): glutamate binds near the hinge of the T1R1 flytrap
and the ribonucleotide binds an adjacent site near its opening,
stabilizing the closed form. Read this as an IMP that binds only the
glutamate-occupied receptor and holds the glutamate in until it leaves.

PMID 15087236 (Ozeck et al. 2004, human T1R1/T1R3 in HEK293): glutamate
lowers cAMP and raises ERK phosphorylation, both blocked by pertussis
toxin. Let either occupied state catalyze exchange on the existing Gi2
heterotrimer. Taste cells use gustducin, which this cell lacks. Gi2
stands in for the Gi family with no isoform claim.

External IMP is the l10_nt5e bath pool, so ecto-5'-nucleotidase removes
the enhancer while the receptor holds it. Compare Gi2-GTP, EAAT2 uptake
and inosine release at matched glutamate with and without IMP. Nothing
happens without a surface receptor, which is absent by default.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_tas1r3 import occupied
from runs.contributions.l08_gnai2 import active, resting
from runs.contributions.l10_cyclase import gdp, gtp
from runs.contributions.l10_nt5e import imp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RibonucleotideLock(Component):
    source = (
        "PMID 19104071 two-site flytrap model, PMID 11917125 enhancement. "
        "No affinity or fold shift is transcribed from either paper. "
        "Assumed: 1/(U T) IMP association and 0.5/T release, a 0.5 U "
        "midpoint under the 1 mM per U bath convention of l10_nt5e. "
        "Glutamate cannot leave while IMP is bound, so enhancement appears "
        "as longer glutamate residence, not as a higher exchange constant. "
        "One receptor holds one glutamate and one IMP."
    )
    occupied: Stock = reads_amount(U)
    nucleotide: Stock = reads_amount(U)
    locked: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    close = cycle(rate=association * occupied * nucleotide,
                  per_cycle=[move(1, occupied, locked), spend(1, nucleotide)],
                  publish_extent=True)
    reopen = cycle(rate=release * locked,
                   per_cycle=[move(1, locked, occupied), form(1, nucleotide)])


class UmamiGiExchange(Component):
    source = (
        "PMID 15087236, pertussis-toxin-sensitive output in HEK293. No "
        "rate measured. Borrow the 1/(U U T) receptor-catalyzed exchange "
        "of l08_gnai2 for both occupied states. The receptor is read and "
        "retained. GTP replaces bound GDP, and l08_gnai2 keeps the only "
        "hydrolysis. Gi2 substitutes for gustducin by assumption."
    )
    occupied: Stock = reads_amount(U)
    locked: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    exchange = parameter(1 / (U * U * T), nonnegative=True)
    by_glutamate = cycle(rate=exchange * occupied * ready * gtp,
                         per_cycle=[move(1, ready, active), move(1, gtp, gdp)],
                         publish_extent=True)
    by_locked = cycle(rate=exchange * locked * ready * gtp,
                      per_cycle=[move(1, ready, active), move(1, gtp, gdp)],
                      publish_extent=True)


locked = cell.stock(cytosol, "umami_glutamate_imp_occupied", U)
parts: tuple[Component, ...] = (
    RibonucleotideLock(occupied=occupied, nucleotide=imp, locked=locked).named("l06_umami_imp_lock"),
    UmamiGiExchange(occupied=occupied, locked=locked, ready=resting, active=active,
                    gtp=gtp, gdp=gdp).named("l06_umami_gi_exchange"),
)
# The locked state counts once in the receptor, glutamate and IMP totals.
start: dict[Stock, Quantity] = {locked: 0 * U}
