"""An optional TRPV1 cohort draws on shared sodium and calcium aliquots.

R03 Q8NER1 rows 554067 and 554088 (ISS), 554096 (IDA). Rat TRPV1
EM and permeability summary in PMC2396679 support a tetramer and Ca
preference over Na. Borrow the ordering only. The independent inward
flows represent a short favorable drive, other ions and charge buffering
implicit. No ligand identity, voltage response or tissue behavior inferred.

Compare equal subunit equivalents initially free or already assembled.
Count four equivalents in each surface channel state. Follow Ca entry
and l10_serca uptake alongside Na entry and l10_nak pump activity.
The receptor permits passive transport. Only the pumps pay ATP costs.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.contributions.l11_pkd1l3 import bath
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Trpv1Pulse(Component):
    source = (
        "Q8NER1 GO:0098703. Pool assembly and surface delivery as "
        "two effective pairings. Use a constant dimensionless stimulus "
        "over the pulse. Assume unit-scale 1 T transitions and simple "
        "closure, without resolving long-term desensitization. Adopt "
        "TRPM1 calcium entry scale and half that coefficient for sodium."
    )
    monomer: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    open_channel: Stock = reads_amount(U)
    ca_out: Stock = reads_amount(U)
    ca_in: Stock = reads_amount(U)
    na_out: Stock = reads_amount(U)
    na_in: Stock = reads_amount(U)
    assembly = parameter(1 / (U * T), nonnegative=True)
    stimulus = parameter(1, within=(0, 1))
    opening = parameter(1 / T, nonnegative=True)
    closing = parameter(1 / T, nonnegative=True)
    ca_flux = parameter(1 / (U * T), nonnegative=True)
    na_flux = parameter(0.5 / (U * T), nonnegative=True)
    pair_up = cycle(
        rate=assembly * monomer * monomer,
        per_cycle=[spend(2, monomer), form(1, pair)],
    )
    assemble = cycle(
        rate=assembly * pair * pair,
        per_cycle=[spend(2, pair), form(1, closed)],
    )
    gate = flow(source=closed, target=open_channel, rate=stimulus * opening * closed)
    reset = flow(source=open_channel, target=closed, rate=closing * open_channel)
    calcium_entry = flow(
        source=ca_out, target=ca_in, rate=ca_flux * open_channel * ca_out, publish_total=True,
    )
    sodium_entry = flow(
        source=na_out, target=na_in, rate=na_flux * open_channel * na_out, publish_total=True,
    )


monomer, pair, closed, opened = (
    cell.stock(cytosol, "trpv1_" + state, U) for state in ("monomer", "pair", "closed", "opened")
)
pulse = Trpv1Pulse(
    monomer=monomer, pair=pair, closed=closed, open_channel=opened,
    ca_out=bath, ca_in=calcium, na_out=sodium_out, na_in=sodium_in,
)
parts: tuple[Component, ...] = (pulse,)
# Supply a closed cohort of folded subunits. No new synthesis or loss during the pulse.
start: dict[Stock, Quantity] = {monomer: 0 * U, pair: 0 * U, closed: 0 * U, opened: 0 * U}
