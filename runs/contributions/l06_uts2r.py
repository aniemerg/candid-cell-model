"""Q9UKP6 UTS2R (GPR14). Urotensin II holds shared Gq and also feeds Gi2.

PMID 10499587 (Ames et al. 1999, recombinant human GPR14): human
urotensin II binds with high affinity and the binding is coupled to
calcium mobilization. PMID 12503613 (Ziltener et al. 2002, CHO cells
with human GPR14): a rapid calcium rise, PLC involvement and an
unexpected Gi/o contribution to ERK1/2 phosphorylation. PMID 18314227
(Brailoiu et al. 2008, human aortic endothelial cells): 1 to 100 nM
raises calcium under flow and the response desensitizes.

One peptide binds one surface receptor. The occupied receptor captures
one resting Gq of l09_mrgprx4 into a ternary state, and GTP loading
releases Gq-GTP to the existing PLC routes and returns the occupied
receptor. An occupied receptor that is not holding Gq can instead
catalyze exchange on the Gi2 heterotrimer of l08_gnai2. Gq held in the
ternary state is unavailable to the other Gq-coupled receptors, and a
receptor holding Gq is unavailable for the Gi2 step.

No receptor and no peptide by default, as in the vascular context the
sources describe. Compare Gq-GTP, PLC cleavage and Gi2-GTP for a peptide
pulse at matched Gq with and without a competing Gq-coupled receptor.
Internalization, recycling and desensitization are not resolved.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter,
    proportional, reads_amount, share, spend,
)
from runs.contributions.l08_gnai2 import active as gi_active, resting as gi_resting
from runs.contributions.l09_mrgprx4 import active as gq_active, resting as gq_resting
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gdp, gtp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class UrotensinSignal(Component):
    source = (
        "PMIDs 10499587, 12503613 and 18314227. No affinity or rate is "
        "transcribed from them. Borrow the l01_tacr3 scheme and scales: "
        "1/(U T) peptide and Gq encounters, 1/T Gq escape and 1/(U T) GTP "
        "loading. Assumed: 0.1/T peptide release, ten times slower than "
        "the tachykinin value, for a high-affinity peptide with a "
        "long-lasting response. Assumed: Gi2 exchange at 0.25/(U U T), a "
        "quarter of the l08_gnai2 receptor constant, as the minor branch. "
        "The Gi family member is not identified by the source. Gi2 is the "
        "one this cell carries."
    )
    ligand: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    ternary: Stock = reads_amount(U)
    gq_resting: Stock = reads_amount(U)
    gq_active: Stock = reads_amount(U)
    gi_resting: Stock = reads_amount(U)
    gi_active: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    peptide_release = parameter(0.1 / T, nonnegative=True)
    coupling = parameter(1 / (U * T), nonnegative=True)
    escape_rate = parameter(1 / T, nonnegative=True)
    activation = parameter(1 / (U * T), nonnegative=True)
    gi_exchange = parameter(0.25 / (U * U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    occupied_access = share(bound, capacity=ceiling * bound, grant=proportional)
    coupled_access = share(ternary, capacity=ceiling * ternary, grant=proportional)
    bind = cycle(rate=association * ligand * receptor,
                 per_cycle=[spend(1, ligand), move(1, receptor, bound)])
    unbind = cycle(rate=peptide_release * bound,
                   per_cycle=[form(1, ligand), move(1, bound, receptor)])
    capture = cycle(rate=coupling * bound * gq_resting,
                    per_cycle=[spend(1, gq_resting), move(1, bound, ternary)])
    escape = cycle(rate=escape_rate * ternary,
                   per_cycle=[form(1, gq_resting), move(1, ternary, bound)])
    exchange = cycle(rate=activation * ternary * donor,
                     per_cycle=[move(1, ternary, bound), form(1, gq_active),
                                move(1, donor, displaced)], publish_extent=True)
    gi_branch = cycle(rate=gi_exchange * bound * gi_resting * donor,
                      per_cycle=[move(1, gi_resting, gi_active), move(1, donor, displaced)],
                      publish_extent=True)


# Index the extracellular peptide at the cytosolic interface as for TACR3.
peptide = cell.stock(cytosol, "outside_urotensin_2", U)
surface = cell.stock(cytosol, "surface_uts2r", U)
occupied = cell.stock(cytosol, "urotensin_2_uts2r", U)
coupled = cell.stock(cytosol, "urotensin_2_uts2r_gnaq_gdp", U)
parts: tuple[Component, ...] = (
    UrotensinSignal(ligand=peptide, receptor=surface, bound=occupied, ternary=coupled,
                    gq_resting=gq_resting, gq_active=gq_active, gi_resting=gi_resting,
                    gi_active=gi_active, donor=gtp, displaced=gdp).named("l06_uts2r_signal"),
    synthesis(surface, 0 * U / T, source="Optional surface delivery in a receptor-positive cell."),
    degradation(surface, 0.05 / T, source="Borrow the 20 T free surface lifetime used for GPR52."),
    Access(pool=surface).named("surface_uts2r_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (peptide, surface, occupied, coupled)}
