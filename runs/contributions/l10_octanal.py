"""MAR20037 RHEA:59905. For a finite interfacial C8 aldehyde pulse
compare LDH and GSR redox input. Each C8 acid reduces one cofactor,
then can enter the matrix for ACSM4 or ACSF2. No CoA transfer across
the membrane. Assume negligible simultaneous C16 loading.

MAR20040 RHEA:59909. At equal octanal add a C6 aldehyde pulse.
Compare C8 delivery with C6 available to ACSM1. Both acids preserve
their respective chains through oxidation and optional matrix entry.

MAR20042 RHEA:59917. At fixed initial NADP+ compare saturated C8 acid
delivery and NADPH available to GSR with a lipid-derived trans-2-octenal
pulse. Hold the resulting trans acid separately from octanoate pending
evidence for matrix activation. Each oxidation retains one C8 chain.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions.l05_txnrd1 import nadp, nadph
from runs.contributions.l03_acot9_c6 import acid as matrix_c6
from runs.contributions.l06_ldh4 import nad, nadh
from runs.contributions.l08_aldh3b1 import active
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_acsm4 import octanoate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class OctanalOxidation(Component):
    source = (
        "P43353 PMC3457645 human recombinant apparent Km octanal 8 µM "
        "with NAD+, NAD+ 316 µM, NADP+ 1041 µM. At 100 µM/U assume "
        "same aldehyde midpoint with either cofactor, independent "
        "aldehyde binding, competitive cofactor occupancy and equal "
        "1/T maximum. Buffer water and H+. PMC8082564 mouse liver "
        "free octanoate use motivates optional net hepatic delivery "
        "with rapid matrix trapping. Assume 1/T when selected. "
        "For hexanal use PMC3457645 Table 2 apparent Km 62 µM and "
        "NAD-dependent Vmax ratio 679/1239 (both nmol/min/mg), borrowed "
        "also for NADP+. Treat C6 transport as an independent hypothesis."
    )
    sites: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    imported: Stock = reads_amount(U)
    shorter: Stock = reads_amount(U)
    unsaturated: Stock = reads_amount(U)
    trans_acid: Stock = reads_amount(U)
    c6: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    n: Stock = reads_amount(U)
    nh: Stock = reads_amount(U)
    p: Stock = reads_amount(U)
    ph: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    transport = parameter(0 / T, nonnegative=True)
    transport_c6 = parameter(0 / T, nonnegative=True)
    _n = n / (3.16 * U)
    _p = p / (10.41 * U)
    _eight = aldehyde / (0.08 * U)
    _six = shorter / (0.62 * U)
    # PMC3457645 human ALDH3B1 supports trans-2-octenal use.
    # Borrow octanal midpoint and maximum for the trans isomer.
    # MAR20043 RHEA:59921. At matched oxidized cofactors compare
    # NADH delivery to LDH and NADPH delivery to GSR. Use the same
    # dinucleotide occupancy factors as the two saturated aldehydes.
    trans_km = parameter(0.08 * U, within=(0.001, 1000))
    _trans = unsaturated / trans_km
    _capacity = turnover * sites / (1 + _eight + _six + _trans) / (1 + _n + _p)
    trans_nadp = cycle(rate=_capacity * _trans * _p,
                       per_cycle=[move(1, unsaturated, trans_acid), move(1, p, ph)],
                       publish_extent=True)
    trans_nad = cycle(rate=_capacity * _trans * _n,
                      per_cycle=[move(1, unsaturated, trans_acid), move(1, n, nh)],
                      publish_extent=True)
    _rate = _capacity * _eight
    _short_rate = _capacity * _six * (679 / 1239)
    short_nad = cycle(rate=_short_rate * _n, per_cycle=[move(1, shorter, c6), move(1, n, nh)],
                      publish_extent=True)
    short_nadp = cycle(rate=_short_rate * _p, per_cycle=[move(1, shorter, c6), move(1, p, ph)],
                       publish_extent=True)
    deliver_c6 = flow(source=c6, target=local, rate=transport_c6 * c6, publish_total=True)
    use_nad = cycle(rate=_rate * _n, per_cycle=[move(1, aldehyde, acid), move(1, n, nh)],
                    publish_extent=True)
    use_nadp = cycle(rate=_rate * _p, per_cycle=[move(1, aldehyde, acid), move(1, p, ph)],
                     publish_extent=True)
    deliver = flow(source=acid, target=imported, rate=transport * acid, publish_total=True)


substrate = cell.stock(cytosol, "octanal", U)
acid = cell.stock(cytosol, "octanoate", U)
hexanal = cell.stock(cytosol, "hexanal", U)
hexanoate = cell.stock(cytosol, "hexanoate", U)
octenal = cell.stock(cytosol, "trans_2_octenal", U)
octenoate = cell.stock(cytosol, "trans_2_octenoate", U)
route = OctanalOxidation(sites=active, aldehyde=substrate, acid=acid, imported=octanoate,
                         unsaturated=octenal, trans_acid=octenoate,
                         shorter=hexanal, c6=hexanoate, local=matrix_c6,
                         n=nad, nh=nadh, p=nadp, ph=nadph)
parts: tuple[Component, ...] = (route, Access(pool=substrate).named("octanal_access"),
                                Access(pool=octenal).named("trans_octenal_access"),
                                Access(pool=hexanal).named("hexanal_access"))
start: dict[Stock, Quantity] = {substrate: 0 * U, acid: 0 * U, hexanal: 0 * U, hexanoate: 0 * U}
start.update({octenal: 0 * U, octenoate: 0 * U})
