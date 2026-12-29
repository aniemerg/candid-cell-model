"""TRPC7 Q9HCX4 RHEA:29671. PMID 22183723 reported the
strongest inhibition by phosphoinositide depletion for TRPC7 among
TRPC3/6/7. Couple opening to both the PLC product DAG and residual
PIP2. Thus sustained PLC action can remove permission for opening
even when DAG persists.

Compare PMCA and sodium pump turnover under equal BDKRB2 pulses
with and without lipid replenishment. Count closed plus conducting
tetramers over this short pulse. Neither lipid is consumed by gating.
Na and Ca enter independently from their respective baths.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l01_trpc15 import TrpcPulse, sodium_out, sodium_in, bath, calcium
from runs.contributions.l05_bdkrb2 import dag, pip2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TrpcSeven(TrpcPulse):
    source = (
        "Assume rapid independent occupancies at 0.5 U each and "
        "2/T maximal opening as in TRPC3. Retain the 1 T conducting "
        "lifetime and 0.15/(U T) ion coefficients at fixed inward drive."
    )
    signal: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    opening = parameter(2 / T, nonnegative=True)
    permission = parameter(0.5 * U, within=(0.001, 1000))
    _available = TrpcPulse.closed * lipid / (permission + lipid)
    gate = flow(source=TrpcPulse.closed, target=TrpcPulse.conducting,
                rate=opening * _available * signal / (0.5 * U + signal))


closed = cell.stock(cytosol, "surface_trpc7_closed", U)
opened = cell.stock(cytosol, "surface_trpc7_open", U)
route = TrpcSeven(closed=closed, conducting=opened, signal=dag, lipid=pip2,
                  na_bath=sodium_out, ca_bath=bath, na=sodium_in, ca=calcium)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {closed: 0 * U, opened: 0 * U}
