"""ROCK2 (O75116) and radixin P35241.

PMID 9456324 supports radixin Thr564 phosphorylation and disruption
of head-tail contacts without changing intrinsic tail binding to actin.
Borrow the l01_ezrin ordering with PIP2-dependent unmasking, assigning
tethering only to the persistently open form as a limiting case. Use
the same dilute ROCK2 regime. PMID 16615918 supports NHERF1 binding
to the exposed radixin FERM domain. Assume one NHERF1 per tether
during a slow exchange interval. This state records a cortical pool
before transporter recruitment, without blocking the PDZ sites forever.

Compare early free scaffold available to NaPi-IIa with and without
the RDX pulse. The anchored state retains one NHERF1, phosphorylated
radixin, PIP2 and filament unit. Count both tethers in polymer balance.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.destinations import filament
from runs.contributions.l01_ezrin import EzrinTether
from runs.contributions.l02_arhgap18 import signal
from runs.contributions.l05_bdkrb2 import pip2
from runs.contributions.l08_taut import nherf1
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_rock2 import kinase
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RadixinTether(EzrinTether):
    source = __doc__
    adapter: Stock = reads_amount(U)
    anchored: Stock = reads_amount(U)
    # Match ezrin docking times. Only unoccupied tethers detach.
    limit = parameter(2 / T, nonnegative=True)
    tether_access = share(EzrinTether.tether, capacity=limit * EzrinTether.tether, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    recruit = cycle(rate=capture * EzrinTether.tether * adapter,
                    per_cycle=[move(1, EzrinTether.tether, anchored), spend(1, adapter)], publish_extent=True)
    leave_adapter = cycle(rate=release * anchored,
                          per_cycle=[move(1, anchored, EzrinTether.tether), form(1, adapter)])


free, docked, marked, tether, anchored = (
    cell.stock(cytosol, name, U) for name in (
        "mobile_rdx", "rdx_pip2", "rdx_pip2_pthr564", "rdx_pip2_pthr564_actb", "rdx_tether_nherf1",
    )
)
parts: tuple[Component, ...] = (
    RadixinTether(rock=kinase, rho=signal, lipid=pip2, actin=filament, free=free, docked=docked,
                  marked=marked, tether=tether, atp=atp_c, adp=adp_c, pi=phosphate_c,
                  adapter=nherf1, anchored=anchored),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, docked, marked, tether, anchored)}
