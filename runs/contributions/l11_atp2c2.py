"""Optional active Golgi SPCA2 pulse, separate from proton exchange.

At fixed calcium and manganese compare TMEM165 transport and NCKX5
reverse flux with the ATPase omitted. Each transported divalent leaves
cytosol, enters Golgi and costs one ATP. Sum both extents for Pi release.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l09_tmem165 import mn, stored
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_nckx5 import ca
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class GolgiSpcaTwo(Component):
    source = (
        "O75185 RHEA:18105. PMID 30923126 purified reconstituted human "
        "SPCA2. Apparent ATPase activation midpoints 0.03 micromolar Ca "
        "and 0.06 micromolar Mn. At TMEM165's assumed 100 micromolar/U "
        "use 0.0003 and 0.0006 U. Approximate competition at one site, "
        "equal limiting turnover 0.1/T at unit ATP and 2/T manganese "
        "access cap. SERCA owns calcium access. Assume tight coupling "
        "and buffered protons and water. Omit pump-independent effects."
    )
    carrier: Stock = reads_amount(U)
    ca: Stock = reads_amount(U)
    mn: Stock = reads_amount(U)
    ca_g: Stock = reads_amount(U)
    mn_g: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(0.1 / (U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(mn, capacity=ceiling * mn, grant=proportional)
    _ca = ca / (0.0003 * U)
    _mn = mn / (0.0006 * U)
    _rate = activity * carrier * atp / (1 + _ca + _mn)
    pump_ca = cycle(rate=_rate * _ca,
                    per_cycle=[move(1, ca, ca_g), move(1, atp, adp), form(1, pi)], publish_extent=True)
    pump_mn = cycle(rate=_rate * _mn,
                    per_cycle=[move(1, mn, mn_g), move(1, atp, adp), form(1, pi)], publish_extent=True)


carrier = cell.stock(cytosol, "golgi_active_spca2", U)
route = GolgiSpcaTwo(carrier=carrier, ca=calcium, mn=mn, ca_g=ca, mn_g=stored,
                     atp=atp_c, adp=adp_c, pi=phosphate_c)
supply = synthesis(carrier, 0 * U / T, source="Optional Golgi SPCA2 pulse.")
loss = degradation(carrier, 0.1 / T, source="Borrow TMEM165 illustrative 10 T lifetime.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {carrier: 0 * U}
