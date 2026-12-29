"""O14893, PMIDs 21816274 and 31799625. Gemin2 binds SMN and
constrains the five-Sm intermediate until cognate RNA entry. Count
one Gemin2 per competent SMN slot including loaded slots. Resolve
exchange only on empty slots. Other SMN proteins stay together by
assumption. Keep existing supply and turnover of assembled slots.
Leave the reserved B-D3 pair implicit until RNA completes the ring.

At equal SMN lacking Gemin2 vary free Gemin2 for loaded sets and
delivery of U1 versus U2. Count Gemin2 in every competent slot as
well as free, and SMN in vacant cores plus all competent states.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_smn import smn
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SmnCompetence(Component):
    source = (
        "Assume 1 T assembly at 0.25 U partner like Gemin3/4. Allow "
        "slow 25 T dissociation matching the SMN retirement scale."
    )
    core: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    capture = parameter(4 / (U * T), nonnegative=True)
    release = parameter(0.04 / T, nonnegative=True)
    bind = cycle(rate=capture * core * partner,
                 per_cycle=[move(1, core, ready), spend(1, partner)], publish_extent=True)
    leave = cycle(rate=release * ready,
                  per_cycle=[move(1, ready, core), form(1, partner)])


core = cell.stock(cytosol, "smn_without_gemin2", U)
gemin2 = cell.stock(cytosol, "free_gemin2", U)
parts: tuple[Component, ...] = (SmnCompetence(core=core, partner=gemin2, ready=smn),)
start: dict[Stock, Quantity] = {core: 0 * U, gemin2: 0 * U}
