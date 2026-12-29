"""PMID 28040730, human pulse chase and CHCHD4 trapping, two NDUFB10
disulfides. Assume separate encounters with the same relay for each
bridge. Exact sequence of exchanges unresolved. Matrix indexes IMS
as in l02_gfer. Count one held CHCHD4 per mixed intermediate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_gfer import oxidized, reduced
from runs.contributions.l03_fastk import missing
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class B10Oxidation(Component):
    source = "Borrow COX17 encounter at 1/(U T) and mixed disulfide residence 1 T."
    client: Stock = reads_amount(U)
    ox: Stock = reads_amount(U)
    mixed: Stock = reads_amount(U)
    folded: Stock = reads_amount(U)
    red: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    resolve = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=capture * client * ox, per_cycle=[move(1, client, mixed), spend(1, ox)])
    release = cycle(rate=resolve * mixed, per_cycle=[move(1, mixed, folded), form(1, red)],
                    publish_extent=True)


class B10Incorporation(Component):
    source = (
        "One folded subunit per complex I set. Assume partner capture at "
        "1/(U T) as for ND6. Set reservation before ND6 bookkeeping "
        "does not impose a physical order of membrane module joining."
    )
    mature: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    pending: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    join = cycle(rate=association * mature * partners,
                 per_cycle=[move(1, partners, pending), spend(1, mature)], publish_extent=True)


incoming, first, one, second, two, partners = states = tuple(
    cell.stock(matrix, name, U) for name in (
        "ims_incoming_ndufb10", "ims_chchd4_ndufb10_first", "ims_ndufb10_one_ss",
        "ims_chchd4_ndufb10_second", "ims_ndufb10_two_ss", "complex_i_sets_missing_b10_and_nd6",
    )
)
parts: tuple[Component, ...] = (
    B10Oxidation(client=incoming, ox=oxidized, mixed=first, folded=one, red=reduced).named("b10_first"),
    B10Oxidation(client=one, ox=oxidized, mixed=second, folded=two, red=reduced).named("b10_second"),
    B10Incorporation(mature=two, partners=partners, pending=missing),
)
# Pulse matched partners and incoming with available ND6. The sum of
# five B10 states plus join extent stays fixed as TIM9 competes for relay.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
