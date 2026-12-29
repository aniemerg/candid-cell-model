"""Cardiac RyR2 assembly and recovery after calcium discharge.

Compare four SR subunit units against one ready tetramer in a Cav1.2
pulse. Include recovering, refractory, ready and open tetramers at
four subunits apiece. Free luminal calcium after HRC binding affects
readiness for a later trigger without additional calcium withdrawal.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l10_serca import stored
from runs.contributions.l11_ryr1 import RyanodineAssembly
from runs.contributions.l12_cav12 import ready, refractory
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CardiacAssembly(RyanodineAssembly):
    source = (
        "Q92736, PMID 27733687 cardiac RyR2 tetramer. Borrow the RyR1 "
        "1/T completion scale for prepositioned sets at cardiac dyads. "
        "No subunit turnover over the excitation window."
    )


class CardiacRecovery(Component):
    source = (
        "PMID 15817631 rat ventricular myocytes, spark amplitude recovery "
        "91 ms and triggering lag ~80 ms. Borrow ordering only. Assume "
        "refilling-dependent recovery followed by a comparable delay. "
        "Use HRC 1 U midpoint and DyadPulse 1/T inactivation scale for "
        "both stages at unit store. No mapping of T to milliseconds."
    )
    reservoir: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    recovering: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    half = parameter(1 * U, within=(0.001, 1000))
    refill = parameter(2 / T, nonnegative=True)
    relaxation = parameter(1 / T, nonnegative=True)
    recover = flow(source=spent, target=recovering,
                   rate=refill * spent * reservoir / (half + reservoir))
    reset = flow(source=recovering, target=available, rate=relaxation * recovering, publish_total=True)


subunits = cell.stock(cytosol, "sr_ryr2_unassembled_subunits", U)
recovering = cell.stock(cytosol, "sr_ryr2_recovering", U)
parts: tuple[Component, ...] = (
    CardiacAssembly(subunits=subunits, available=ready),
    CardiacRecovery(reservoir=stored, spent=refractory, recovering=recovering, available=ready),
)
start: dict[Stock, Quantity] = {subunits: 0 * U, recovering: 0 * U}
