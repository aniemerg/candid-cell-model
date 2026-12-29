"""Q9H410 and Q9Y448. The SKAP link from the KMN to a dynamic plus end.

PMID 23035123 (Wang et al., J Biol Chem 2012;287:39380-39390, human
mitotic cells and in vitro TIRF) is the record that carries a
consequence for this pair: SKAP/KNSTRN physically interacts with MIS13,
that interaction specifies SKAP's kinetochore localisation and MIS13
siRNA abolishes it; SKAP loads and tracks on microtubule plus ends in an
EB1-dependent way in vitro; and in live cells SKAP is required for
kinetochore oscillations and plus-end dynamics, which the authors
summarise as a link between the KMN core complex and dynamic spindle
microtubules. MIS13 is hMis13, the DSN1 subunit of the MIS12 complex
(PMID 17981135 places c20orf172/hMis13 and DC8/hMis14 in that complex,
and PMID 15502821 reports the same complex reaching Zwint-1 and HEC1).

Why this step and not a second recruitment route. Astrin-SKAP arrival at
the kinetochore is already in the cell: l12_spag5 captures one mitotic
astrin-SKAP complex onto engaged KMN from l01_knl and then loads PP1.
Engaged KMN contains the MIS12 complex, and so the DSN1 subunit this
record names, which is why no parallel DSN1-dependent recruitment is
added here. What the record adds beyond arrival is the plus-end link
itself, and l12_knstrn resolves only the astral EB1 cohort, stating that
kinetochore recruitment is left separate. So this module lets a
KMN-docked astrin-SKAP complex capture one EB1 dimer at a growing end
and release it again.

What changes and what another component sees. Each link takes one EB1
dimer out of mapre1_dimer, the pool l12_knstrn uses for astral tracking
and l01_kif18b, l02_cep43_eb1, l01_map1b_eb and l01_gas2l2 also draw on,
and it takes one docked complex out of kmn_astrin_skap, so less is left
for the PP1 delivery step of l12_spag5 that stabilises end-on
attachment. The route exists only where KMN is already engaged, which is
the conditional state the source requires: with no engaged KMN, and so
no kinetochore MIS12C, there is no kinetochore SKAP and no link.

Measured in the source: the MIS13 dependence of SKAP localisation, the
EB1 dependence of plus-end loading in vitro, and the oscillation and
plus-end dynamics defects after SKAP loss. Not in it: any rate, affinity
or occupancy. Borrowed: the capture 1/(U T), the 1 U accessible-polymer
proxy for end availability and the 1 T residence are l12_knstrn's values
for the same complex binding the same EB1 pool, which keeps the astral
and kinetochore cohorts on one scale. Assumed: one EB1 dimer per link
and that a linked complex neither loads PP1 nor leaves the kinetochore
until the end is released; the oscillation itself is not represented,
because the cell tracks no kinetochore position, so the link count is
the readout. Whether the DSN1 contact also holds SKAP at the kinetochore
independently of NDC80 engagement is unresolved here, not zero.

Implemented and parse-checked only; not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_mapre1 import eb1, polymer
from runs.contributions.l12_spag5 import docked
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class KinetochorePlusEnd(Component):
    """One KMN-docked astrin-SKAP complex holding one EB1-marked end."""
    source = (
        "PMID 23035123: SKAP localises to kinetochores through MIS13/DSN1, "
        "loads on plus ends in an EB1-dependent way in vitro, and is "
        "required for kinetochore oscillations and plus-end dynamics. "
        "Direction only; no rate is taken from it. Borrow l12_knstrn's "
        "1/(U T) capture, 1 U accessible-polymer proxy for end "
        "availability and 1 T residence for the same complex and the same "
        "EB1 pool. Assume one EB1 dimer per link and that a linked "
        "complex neither loads PP1 nor leaves until the end is released."
    )
    held: Stock = reads_amount(U)
    end: Stock = reads_amount(U)
    track: Stock = reads_amount(U)
    linked: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    engage = cycle(rate=capture * held * end * track / (1 * U + track),
                   per_cycle=[move(1, held, linked), spend(1, end)], publish_extent=True)
    detach = cycle(rate=off * linked,
                   per_cycle=[move(1, linked, held), form(1, end)])


linked = cell.stock(cytosol, "kmn_astrin_skap_eb1_end", U)
parts: tuple[Component, ...] = (
    KinetochorePlusEnd(held=docked, end=eb1, track=polymer,
                       linked=linked).named("l12_dsn1_knstrn_plus_end_link"),
    Access(pool=linked).named("l12_kmn_skap_end_access"),
)
# A linked unit counts once toward engaged KMN and the mitotic astrin-SKAP
# complexes, as l12_spag5 counts docked and held, and once toward EB1 dimers.
# kmn_astrin_skap keeps its one policy in l12_spag5 and mapre1_dimer now
# carries one in l12_mapre1, its owner. Neither is duplicated here.
# Compare link count, astral EB1 tracking in l12_knstrn and PP1-loaded
# astrin in l12_spag5 across EB1 input at fixed engaged KMN.
start: dict[Stock, Quantity] = {linked: 0 * U}
