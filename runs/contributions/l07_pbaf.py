"""Optional ACTL6B-PBAF partition of the nuclear remodeling pool.

CPX-1196 and CPX-4207 share SMARCA4 (P51532) and other subunits. Count
functional sets, since (0) entries leave stoichiometry unresolved. PMID
12368262 places BAF53b in postmitotic neuronal complexes in vertebrates.
This context motivates an optional free ACTL6B pool (e.g.
0.5 U instead of the default absent cohort). Specific competition between
PBAF and GBAF is an assumption, not established by neuronal expression.

Lump disassembly and reassembly into reversible repartition of a common
ATPase core. GBAF and PBAF complements are buffered. New cores enter via
GBAF and leave only from this state, so the PBAF cohort must first
release its core. No instantaneous exchange of subunits is implied.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional,
    reads_amount, share, spend,
)
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class CoreAllocation(Component):
    source = "CPX-1196, CPX-4207. Borrow the illustrative mediator partition timescale."
    baseline: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    specialized: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(baseline, capacity=ceiling * baseline, grant=proportional)
    assemble = cycle(
        rate=association * baseline * partners,
        per_cycle=[spend(1, baseline), spend(1, partners), form(1, specialized)],
    )
    return_core = cycle(
        rate=release * specialized,
        per_cycle=[spend(1, specialized), form(1, baseline), form(1, partners)],
    )


class PBAFOpening(Component):
    source = (
        "CPX-1196 Description. Hypothesize net opening at permissive promoters. "
        "One ATP equivalent per effective opening, no molecular step count. "
        "Assume rapid nuclear nucleotide exchange with cytosol and use the "
        "GBAF opening scale at 1 U ATP. Shared ATP access limits demands."
    )
    enzyme: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    ceiling = parameter(4 / T, nonnegative=True)
    access = share(closed, capacity=ceiling * closed, grant=proportional)
    activity = parameter(0.4 / (U * U * T), nonnegative=True)
    remodel = cycle(
        rate=activity * enzyme * closed * atp,
        per_cycle=[spend(1, closed), spend(1, atp), form(1, opened), form(1, adp), form(1, phosphate)],
        publish_extent=True,
    )


gbaf = cell.stock(nucleus, "active_gbaf", U)
partners = cell.stock(nucleus, "free_actl6b", U)
pbaf = cell.stock(nucleus, "active_actl6b_pbaf", U)
start: dict[Stock, Quantity] = {gbaf: 1 * U, partners: 0 * U, pbaf: 0 * U}
parts: tuple[Component, ...] = (
    synthesis(gbaf, 0.05 * U / T, source="Balance basal replacement of 1 U GBAF."),
    degradation(gbaf, 0.05 / T, source="Borrow SAGA's assumed 20 T mean lifetime."),
    CoreAllocation(baseline=gbaf, partners=partners, specialized=pbaf),
)


class RemodelerAccess(Component):
    source = "Competing assemblies share an illustrative two pool equivalents per T."
    pool: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(pool, capacity=ceiling * pool, grant=proportional)


# ACTL6B is also available to alternative assemblies. SMARCA2 is
# distinct from PBAF's SMARCA4. Limit loss to free SMARCA2.
actl6b = partners
smarca2 = cell.stock(nucleus, "free_smarca2", U)
start[smarca2] = 1 * U
parts += (
    RemodelerAccess(pool=actl6b).named("actl6b_access"),
    RemodelerAccess(pool=smarca2).named("smarca2_access"),
    synthesis(smarca2, 0.05 * U / T, source="Assume replacement at a free pool of 1 U."),
    degradation(smarca2, 0.05 / T, source="Borrow GBAF's 20 T free lifetime."),
)
