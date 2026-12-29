"""Q9H7D0 DOCK5. RhoG-GTP opens DOCK5/ELMO1 and is held while RAC1 loads.

PMID 38857861 (Kukimoto-Niino 2024), cryo-EM and biochemistry with
purified proteins: DOCK5/ELMO1 alone is closed. RhoG binds both
ELMO1 and DOCK5 in an open RhoG/DOCK5/ELMO1/Rac1 complex. RhoG
raises the Rac GEF activity of DOCK5/ELMO1 and its affinity for
Rac1. PMID 19004829: DOCK5 supports Caco-2 spreading and migration.

The recruited partner is RhoG-GTP. Each open complex holds one,
so that RhoG is not available to kinectin for the l12_ktn1_motor
ER transit. In exchange the open complex captures RAC1-GDP,
releases its GDP, and returns RAC1-GTP on GTP loading. The closed
complex keeps a low direct activity. RAC1-GTP then serves the
existing effector and GAP routes, and RhoGDI in l02_plxnb3 competes
for the same RAC1-GDP.

The owner labels its RhoG-GTP pulse as ER associated. Using it here
assumes one membrane-accessible RhoG-GTP cohort reaches both sites
within the pulse. RhoG nucleotide cycling and the suggested PIP3
contact of DOCK5 are not resolved.

Compare RAC1-GTP and peripheral kinectin at equal RhoG-GTP with
and without DOCK5/ELMO1. Total RhoG adds both open forms. Total
RAC1 adds the nucleotide-free form. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gdp, gtp
from runs.contributions.l11_armus import rac
from runs.contributions.l12_kalrn import inactive
from runs.contributions.l12_ktn1_motor import rho
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RhoGDockRelay(Component):
    source = (
        "PMID 38857861. Direction and the two RhoG contacts are "
        "measured with purified proteins. No rate constant is "
        "transferred. Borrowed: 1/(U T) capture and 2 T residence, and "
        "the two-stage exchange with 1/(U T) steps used for DOCK4 and "
        "DOCK9. Assumed: one RhoG per DOCK5/ELMO1 pair, RhoG stays "
        "bound through each RAC1 turnover, and closed complexes act "
        "at 10% of the 1/(U^2 T) dilute scale. The GEF is retained."
    )
    closed: Stock = reads_amount(U)
    switch: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    opening = parameter(1 / (U * T), nonnegative=True)
    closing = parameter(0.5 / T, nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    loading = parameter(1 / (U * T), nonnegative=True)
    basal = parameter(0.1 / (U * U * T), nonnegative=True)
    engage = cycle(rate=opening * closed * switch,
                   per_cycle=[move(1, closed, opened), spend(1, switch)], publish_extent=True)
    disengage = cycle(rate=closing * opened,
                      per_cycle=[move(1, opened, closed), form(1, switch)])
    take = cycle(rate=capture * opened * resting,
                 per_cycle=[move(1, opened, held), spend(1, resting), form(1, released)])
    load = cycle(rate=loading * held * donor,
                 per_cycle=[move(1, held, opened), spend(1, donor), form(1, active)],
                 publish_extent=True)
    idle_exchange = cycle(rate=basal * closed * resting * donor,
                          per_cycle=[move(1, resting, active), move(1, donor, released)],
                          publish_extent=True)


closed = cell.stock(cytosol, "closed_dock5_elmo1", U)
opened = cell.stock(cytosol, "rhog_gtp_dock5_elmo1", U)
held = cell.stock(cytosol, "rhog_gtp_dock5_elmo1_nucleotide_free_rac1", U)
parts: tuple[Component, ...] = (
    RhoGDockRelay(closed=closed, switch=rho, opened=opened, held=held, resting=inactive,
                  active=rac, donor=gtp, released=gdp).named("l08_dock5_rhog_relay"),
    Access(pool=closed).named("l08_dock5_elmo1_access"),
    # Neither subunit has a modeled translation. The pair is supplied
    # preassembled, with zero default for cells that lack it.
    synthesis(closed, 0 * U / T, source="Optional DOCK5/ELMO1 pair supply. Zero is a default."),
    degradation(closed, 0.1 / T, source="Borrow the 10 T free lifetime used for DOCK4 and ELMO-DOCK1."),
)
start: dict[Stock, Quantity] = {closed: 0 * U, opened: 0 * U, held: 0 * U}
