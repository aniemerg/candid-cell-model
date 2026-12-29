"""Which ODAM-held subunit is limiting, and what does releasing it change?

A1E959 (ODAM), located in the cell periphery and involved in regulation
of actin cytoskeleton organization, both by direct assay in PMID
25911094 (Lee et al. 2015, J Biol Chem; junctional epithelium
attachment experiments), which reports that ODAM works through
ARHGEF5, a Rho guanine nucleotide exchange factor, to activate RhoA,
with ODAM sitting between an integrin contact and that exchange factor
at the cell periphery.

The limiting subunit, and what its release changes. The exchange
factor is the limiting one here. ODAM has no catalytic activity of its
own: what it does is hold ARHGEF5 where RhoA is, so a factor that is
not held is a factor that is not loading RhoA. In this cell that
matters because the RhoA switch of l02_arhgap18 drives its exchange
from an aggregate active-GEF pool that starts at zero and has no
source at all, so every RhoA-GTP in the model currently comes from a
knob nobody sets. This module gives it a named source: the
ODAM:ARHGEF5 complex, which loads membrane RhoA from the same shared
pool, spending one GTP and returning one GDP per round.

Added to the aggregate rate, not replacing it. The existing pool stays
exactly as it is, and what it absorbs is said plainly: every RhoA
exchange factor that is neither identified nor localized, which is most
of them. This adds the identified, periphery-localized increment on
top, as l11_rapgef1 and l12b_rapgef2_magi2 do for their own GTPases
and as those modules state. Release is the other half of the question:
when ODAM falls, the complex dissolves, the factor returns to its free
pool and the increment goes with it, while the aggregate rate carries
on, so the comparison separates the identified contribution from the
background.

What another component sees. More RhoA-GTP is what l02_arhgap18 sends
to mDia1, which elongates filaments from the shared actin monomer pool
into the common filament destination, so the actin organization the GO
annotation records appears as polymer. The ARHGAP18 reset competes in
the other direction, and the membrane RhoA pool is shared, so raising
this increment at fixed pool means less GDP-bound RhoA for every other
exchange route and more substrate for every GAP. Each round also takes
one GTP from the shared l10_cyclase pool and returns one GDP.

What is not claimed. The integrin end of the record's chain is not
modeled: this cell has no junctional epithelium attachment and no
integrin contact for ODAM, so the complex stands on its own and the
periphery is a localization stated in the docstring rather than a
compartment. ODAM's secreted and nuclear locations and its odontogenic
role are outside this step. No tooth, no attachment and no adhesion
strength is represented. The GEF's other substrates and ODAM's other
partners are left out rather than set to zero.

Units and provenance. Measured: the ODAM contact with ARHGEF5 and the
activation of RhoA through it, and ODAM's cell-periphery localization
and its role in regulating actin organization (PMID 25911094, both GO
annotations by direct assay). Borrowed: the 1/(U^2 T) exchange of the
l02_arhgap18 RhoA switch and its accounting, one GTP spent and one GDP
returned per RhoA loaded, reused here so the identified increment and
the aggregate rate share one scale and a revision there reaches both;
1/(U T) association and 0.5/T release, a 2 T dwell, the cell's standard
two-body scale, for the complex; two uses per T for a shared pool from
l09_turnover; a 10 T free lifetime for each partner, the scale used for
free peripheral proteins here. Assumed: one factor per ODAM, and that
only the complex exchanges, which is the record's point and this
module's main assumption. No affinity, copy number or attachment
measurement is converted to U or T.

Illustrative comparison, not a prediction. With membrane RhoA and GTP
supplied and the aggregate GEF pool left at zero, give ODAM and
ARHGEF5 at 0, 0.5 and 1 U and compare the complex, RhoA-GTP, mDia1
elongation and filament, then raise the aggregate pool to see the
identified increment against the background it sits on, and raise
ARHGAP18 to push back the other way. Implemented and parse-checked
only; not exercised in any run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l02_arhgap18 import signal
from runs.contributions.l05_ggtase import membrane
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gdp, gtp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class FactorRecruitment(Component):
    source = (
        "PMID 25911094 places ARHGEF5 between ODAM and RhoA at the cell "
        "periphery, with no affinity, stoichiometry or rate. Assume one "
        "factor per ODAM and borrow the cell's standard 1/(U T) "
        "association with a 2 T dwell. Both partners return whole on "
        "release, which is what makes the factor the limiting subunit: "
        "it is only active while held."
    )
    scaffold: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=association * scaffold * factor,
                 per_cycle=[spend(1, scaffold), spend(1, factor), form(1, pair)],
                 publish_extent=True)
    leave = cycle(rate=off * pair,
                  per_cycle=[spend(1, pair), form(1, scaffold), form(1, factor)])


class LocalizedExchange(Component):
    source = (
        "Only the held factor exchanges, which is the record's point. "
        "Reuse the l02_arhgap18 RhoA switch scale, 1/(U^2 T) at unit "
        "complex, donor and membrane RhoA, and its accounting: one "
        "GDP-bound RhoA and one GTP spent, one RhoA-GTP and one GDP "
        "formed. The complex is retained, so it is catalytic. The "
        "aggregate active-GEF pool of that module is untouched and "
        "keeps absorbing every unidentified and unlocalized exchange "
        "factor; this is the identified increment beside it."
    )
    pair: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    exchange = parameter(1 / (U * U * T), nonnegative=True)
    load = cycle(rate=exchange * pair * donor * mobile,
                 per_cycle=[spend(1, mobile), spend(1, donor), form(1, loaded), form(1, released)],
                 publish_extent=True)


scaffold = cell.stock(cytosol, "peripheral_odam", U)
factor = cell.stock(cytosol, "free_arhgef5", U)
pair = cell.stock(cytosol, "odam_arhgef5", U)
states = (scaffold, factor, pair)
parts: tuple[Component, ...] = (
    # ODAM and the free factor are each claimed by the recruitment and by
    # their own loss, so each takes the one policy of this file. Membrane
    # RhoA keeps the share l02_arhgap18 holds over it and the nucleotides
    # theirs with l10_cyclase; neither gets a second policy here, and the
    # aggregate GEF pool gains neither a source nor a policy. The complex is
    # claimed only by its own release, so it needs none.
    Access(pool=scaffold).named("l12b_peripheral_odam_access"),
    Access(pool=factor).named("l12b_free_arhgef5_access"),
    FactorRecruitment(scaffold=scaffold, factor=factor, pair=pair).named("l12b_odam_arhgef5_pair"),
    LocalizedExchange(pair=pair, mobile=membrane, donor=gtp, loaded=signal,
                      released=gdp).named("l12b_odam_arhgef5_exchange"),
    *(synthesis(s, 0 * U / T,
                source="No translation for this protein in the cell yet. Optional peripheral "
                       "pulse; zero unless a run supplies it, so existing cases are unchanged.")
      for s in (scaffold, factor)),
    *(degradation(s, 0.1 / T,
                  source="No measured half-life. Borrow the 10 T free lifetime this cell uses "
                         "for free peripheral proteins. Complexed protein is not retired, so "
                         "the contact protects both partners while it lasts.")
      for s in (scaffold, factor)),
)
# Count one ODAM and one ARHGEF5 across their free pools and the complex, and
# one RhoA across the membrane GDP pool and the GTP-bound signal, with one
# GTP spent and one GDP returned per round.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
