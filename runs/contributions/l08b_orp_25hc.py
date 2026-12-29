"""R-HSA-8867667. Let the ER-plasma-membrane ORP contact carry 25-HC.

The record moves 25-hydroxycholesterol from the ER membrane to the
plasma membrane, with OSBPL1A, OSBPL3, OSBPL6 and OSBPL9 as the catalyst
group. The cell has the oxysterol and it has the contact, and they were
never joined. l06_ch25h makes ER 25-hydroxycholesterol from cholesterol
and owns it, with its allocation policy, and holds it on INSIG2 with
SCAP and either SREBF; l11_osbp_25hc carries the same oxysterol from the
ER to the Golgi on the VAPA-OSBP contact. The plasma membrane, which
this record names, had no 25-HC at all, and the ER-plasma-membrane
contact that l05_orp6 builds for OSBPL6, one of these four catalysts,
carried only phosphatidylserine.

What this adds. The sterol leg of that same contact: ER 25-HC out
against plasma-membrane PI4P in, one for one, and the reverse, on the
same OSBPL6 carrier and the same two PI4P pools l05_orp6 declares. The
SAC1 hydrolysis that consumes the returned ER PI4P stays in l05_orp6,
which owns it, and so do the four allocation policies on the leaflets;
nothing here duplicates them, which is why the exchange cycles are
written out rather than its class instantiated.

Evidence by kind. Measured, or at least asserted by the record's
references (PMID 24742681, PMID 11802775, PMID 26715851, PMID 23830809):
that this family binds oxysterols and moves them out of the ER membrane.
Only the identity of the step is taken from them; no rate, affinity or
preference between the four paralogues is. Borrowed: the mechanism and
every constant. The one-for-one sterol-for-PI4P exchange and the
1/(U U T) encounter coefficient are those l05_orp6 borrowed from yeast
Osh6p (PMID 26206936) for the phosphatidylserine leg, so the two cargoes
of this contact turn over on one scale. Assumed: that 25-HC and
phosphatidylserine exchange at the same rate and do not exclude each
other on the carrier, each cycle being first order in its own leaflet
pool, so one contact can run both at once; and that OSBPL6 stands for
the whole catalyst group, since the cell has a cohort only for it. The
human ORP6 rate is a hypothesis in l05_orp6 to begin with, from an ISS
annotation, and that caveat carries over here unchanged.

What changes and who sees it. ER 25-hydroxycholesterol and
plasma-membrane PI4P fall together while plasma-membrane 25-HC and ER
PI4P rise, and the reverse when the gradients turn, so the direction is
set by the PI4P gradient that SAC1 maintains rather than by the sterol
itself: that is what energises an ORP exchange and why no net transfer
happens without a surface PI4P pulse. The depleted pool is the one that
matters downstream. ER 25-HC is what INSIG2 holds with SCAP and SREBF1
or SREBF2 in l06_ch25h, so drawing it to the surface lowers that
retention and releases the SREBP route, and it is also what
l11_osbp_25hc sends to the Golgi, so the two ORP routes compete for one
oxysterol under the policy l06_ch25h placed on it. On the other side the
phosphatidylserine leg of l05_orp6 and this sterol leg now compete for
the same plasma-membrane PI4P, which l11_ap2_pip5k also consumes through
PIP5K, so loading one cargo slows the other. The carrier is read and
retained; l05_orp6 owns its supply and its loss.

Not included. The three other paralogues of the catalyst group as
separate cohorts, any preference of one for 25-HC, the return of
plasma-membrane 25-HC by a route other than this exchange, and anything
that reads the surface oxysterol: the new pool is a destination ledger,
and its only exit is back through this contact. That is honest about
where the evidence stops rather than inventing a surface consumer.

Compare ER and surface 25-HC, INSIG2 retention of both SREBFs, the Golgi
25-HC of l11_osbp_25hc and both PI4P pools at matched CH25H as a surface
PI4P pulse is supplied, and again with the contact cohort at zero. Count
the oxysterol across ER, Golgi, surface and the INSIG-held complexes, and
one PI4P moved back per sterol delivered. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l05_orp6 import carrier, er_pi4p, pm_pi4p
from runs.contributions.l06_ch25h import ligand as er_25hc
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SterolForPhosphoinositide(Component):
    source = (
        "R-HSA-8867667 for the step and its OSBPL catalyst group. The "
        "one-for-one sterol-for-PI4P exchange and the 1/(U U T) "
        "encounter coefficient are the l05_orp6 values, borrowed there "
        "from yeast Osh6p (PMID 26206936) for phosphatidylserine; no "
        "human rate for either cargo is measured. Equal effective "
        "membrane areas, both directions on one coefficient, no "
        "competition with the phosphatidylserine leg, and the carrier "
        "read and retained. The returned ER PI4P is hydrolysed by the "
        "SAC1 cycle of l05_orp6, which is not repeated here."
    )
    carrier: Stock = reads_amount(U)
    er_sterol: Stock = reads_amount(U)
    pm_sterol: Stock = reads_amount(U)
    er_pi4p: Stock = reads_amount(U)
    pm_pi4p: Stock = reads_amount(U)
    encounter = parameter(1 / (U * U * T), nonnegative=True)
    deliver = cycle(
        rate=encounter * carrier * er_sterol * pm_pi4p,
        per_cycle=[spend(1, er_sterol), spend(1, pm_pi4p), form(1, pm_sterol), form(1, er_pi4p)],
        publish_extent=True,
    )
    reverse = cycle(
        rate=encounter * carrier * pm_sterol * er_pi4p,
        per_cycle=[spend(1, pm_sterol), spend(1, er_pi4p), form(1, er_sterol), form(1, pm_pi4p)],
        publish_extent=True,
    )


# One new stock, the destination the record names. It starts empty and is
# drawn only by the reverse cycle above, so it needs no policy of its own.
pm_25hc = cell.stock(cytosol, "pm_25_hydroxycholesterol", U)
parts: tuple[Component, ...] = (
    SterolForPhosphoinositide(carrier=carrier, er_sterol=er_25hc, pm_sterol=pm_25hc,
                              er_pi4p=er_pi4p, pm_pi4p=pm_pi4p).named("l08b_orp6_25hc_exchange"),
)
start: dict[Stock, Quantity] = {pm_25hc: 0 * U}
