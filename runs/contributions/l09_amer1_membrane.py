"""GP-Q5JTC6-0090090. Membrane AMER1 holds AXIN before the receptor takes it.

PMID 21498506 (Tanneberger et al. 2011, human cell lines, read as the
abstract): AMER1 binds the armadillo repeats of beta-catenin through its
REA motifs and assembles the destruction complex at the plasma membrane,
recruiting beta-catenin, APC and AXIN. Deleting or mutating its membrane
binding domain, or using the splice variant that lacks it, abolishes both
membrane localization and Wnt inhibition, and artificial membrane
targeting restores it. AMER1 also stabilizes AXIN and counteracts
Wnt-induced AXIN degradation, which again needs membrane localization.

l06_amer1 built the lipid-gated step where free AMER1, free AXIN and an
engaged WNT3A-LRP6 receptor come together at once, so AMER1 had no state
holding AXIN away from the receptor and nothing responded to the
stabilization the paper measures. The resolved intermediate here is
membrane AMER1 with AXIN on it, gated on the same accessible PI(4,5)P2
pool of l05_bdkrb2 with the same half response.

The flux that now depends on it is tankyrase. l07_tnks takes mobile AXIN,
holds it, adds two ADP-ribose units and hands it to RNF146 and the
proteasome, and that is the only route by which AXIN is lost. AXIN on
membrane AMER1 is out of that pool, so ribosylation and tagging fall as
membrane AMER1 rises: stabilization through occupancy, which is what the
sequestration assumes. The intermediate is not a dead end. It also docks
an engaged receptor and becomes the same AMER1-AXIN-WNT3A-LRP6 state
l06_amer1 already primes with GSK3 and CK1, so the receptor route gains a
second entry and competes with tankyrase for the same AXIN.

Not represented: the beta-catenin and APC arms of the scaffold. The cell's
free beta-catenin pool is nuclear (l09_kdm2a) and has no cytosolic
counterpart to recruit, and there is no APC pool, so the REA contact and
the membrane destruction complex itself are left out, which is the larger
half of this paper. What is implemented is the AXIN arm.

AMER1 and the receptor start at zero, so the default cell is unchanged.
With an AMER1 pulse at fixed WNT3A, compare mobile AXIN, ADP-ribosylated
AXIN, retired AXIN and the primed receptor complex. Count each membrane
complex as one AMER1 and one AXIN. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_lgr6 import engaged
from runs.contributions.l05_bdkrb2 import pip2
from runs.contributions.l06_amer1 import bound as receptor_bound, free as amer1
from runs.contributions.l06_cdk14 import axin
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MembraneScaffold(Component):
    source = (
        "PMID 21498506 for the membrane requirement and for AXIN "
        "stabilization; no association constant or rate is reported. "
        "Borrow the l06_amer1 values unchanged: 1/(U U T) capture with a "
        "1 U half response on accessible PI(4,5)P2, and 0.5/T release, "
        "which is also the escape rate of the receptor complex. On those "
        "numbers the scaffold protects AXIN only while it is occupied, so "
        "the size of the stabilization follows from AMER1 abundance and "
        "not from a measured affinity. Receptor docking borrows the same "
        "1/(U T) encounter the receptor route uses at unit partners. "
        "Whether a scaffold complex can also hand AXIN back unprotected "
        "while keeping the receptor is not resolved."
    )
    lipid: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    axin: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    docking = parameter(1 / (U * T), nonnegative=True)
    recruit = cycle(rate=capture * scaffold * axin * lipid / (1 * U + lipid),
                    per_cycle=[spend(1, scaffold), move(1, axin, bound)], publish_extent=True)
    let_go = cycle(rate=release * bound,
                   per_cycle=[move(1, bound, axin), form(1, scaffold)])
    dock = cycle(rate=docking * bound * receptor,
                 per_cycle=[spend(1, bound), spend(1, receptor), form(1, docked)],
                 publish_extent=True)


# Mobile AMER1 keeps its policy in l06_amer1, mobile AXIN its share in
# l06_pth and the engaged receptor its share in l11_tpbg. Only the state
# declared here is new, and it has two draws of its own.
bound = cell.stock(cytosol, "membrane_amer1_axin", U)
parts: tuple[Component, ...] = (
    MembraneScaffold(lipid=pip2, scaffold=amer1, axin=axin, bound=bound, receptor=engaged,
                     docked=receptor_bound).named("l09_amer1_axin_scaffold"),
    Access(pool=bound).named("l09_membrane_amer1_axin_access"),
)
start: dict[Stock, Quantity] = {bound: 0 * U}
