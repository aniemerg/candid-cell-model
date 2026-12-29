"""Human-GEM MAR08478 P27707 RHEA:46043. Native DCK mainly
cytoplasmic in PMID 9804782, with conditional nuclear localization
(see also PMID 9342341). Keep nuclear recruitment off by default.
At equal CNT1 influx and total DCK compare DCTD and CMPK1 use of
dCMP before and after recruitment, especially with high ADP.

Assume fast nucleotide and dG exchange through pores. Resolve
finite dC equilibration to test sensitivity to local substrate lag.
One net ATP transfer converts one dC to dCMP, and one ADP to ATP
on reversal with dCMP returned to dC. Count both dC pools. Site
entry and exit cancel across pools. No new synthesis.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions import l10_dck as d
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class Exchange(Component):
    source = "Assume equal effective volumes and first order exchange. Ignore pore saturation."
    outer: Stock = reads_amount(U)
    inner: Stock = reads_amount(U)
    entry = parameter(0 / T, nonnegative=True)
    exit_rate = parameter(1 / T, nonnegative=True)
    enter = flow(source=outer, target=inner, rate=entry * outer)
    leave = flow(source=inner, target=outer, rate=exit_rate * inner)


class NuclearSalvage(d.DeoxycytidineRecovery):
    source = (
        "Inherit cytosolic donor and substrate competition (PMID 7488121). "
        "MAR08478 permits reverse ATP transfer. Assume 1 percent of forward "
        "coefficient with the same occupancy denominator in the dilute product "
        "limit. Illustrative sensitivity only, no measured equilibrium."
    )
    # MAR08479 RHEA:46039. The same assumed transfer equilibrium
    # for UTP preserves the forward ATP/UTP selectivity in reverse.
    # Compare PKM and RNR use of UDP with varied nuclear dCMP.
    _base = d.DeoxycytidineRecovery
    bias = parameter(0.01, nonnegative=True)
    recover_utp = cycle(
        rate=bias * _base._shared * _base.product * _base.udp,
        per_cycle=[move(1, _base.product, _base.nucleoside), move(1, _base.udp, _base.utp)],
        publish_extent=True,
    )
    recover = cycle(
        rate=bias * _base._shared * _base.product
             * _base.weight * _base.adp,
        per_cycle=[move(1, _base.product, _base.nucleoside),
                   move(1, _base.adp, _base.atp)],
        publish_extent=True,
    )


active = cell.stock(nucleus, "active_dck", U)
dc = cell.stock(nucleus, "deoxycytidine", U)
recruit = Exchange(outer=d.active, inner=active).named("dck_nuclear_entry")
parts: tuple[Component, ...] = (
    recruit,
    d.Access(pool=d.udp).named("cytosolic_udp_access"),
    Exchange(outer=d.dc, inner=dc, entry=1 / T).named("dc_pore_exchange"),
    NuclearSalvage(enzyme=active, nucleoside=dc, product=d.dcmp,
                   guanosine=d.dg, monophosphate=d.dgmp,
                   atp=d.atp_c, adp=d.adp_c, utp=d.utp, udp=d.udp).named("nuclear_dck_nuclearsalvage"),
    d.Access(pool=d.active).named("dck_cytosol_access"),
    d.Access(pool=active).named("dck_nucleus_access"),
    d.Access(pool=dc).named("dc_nucleus_access"),
    degradation(active, 0.05 / T, source="Assume cytosolic DCK lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U, dc: 0 * U}
