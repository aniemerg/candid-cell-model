"""P48051 278520, 278583 and 278588. Optional neuronal GIRK2
homotetramers. doi:10.7554/eLife.15751 reconstituted bilayer study
supports cooperative G beta gamma gating requiring PIP2, with sodium
enhancing activation. Use rapid occupancy without depleting ligands,
appropriate for a small channel pulse. Assume the outward-current
clamp of l05_girk. K loss increases substrate for the shared Na/K pump.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l10_nak import potassium_in, potassium_out, sodium_in
from runs.contributions.l05_bdkrb2 import pip2
from runs.contributions.l11_gnao1 import partner
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GIRK2Pulse(Component):
    source = (
        "Assume stable folded chains, paired dimers and lumped delivery. "
        "Borrow GIRK1/4 closing and permeability scales. Use illustrative "
        "cooperativity two and up to twofold sodium enhancement. Unit "
        "half-response pools are uncalibrated."
    )
    chain: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    transit: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    sodium: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    association = parameter(0.5 / (U * T), nonnegative=True)
    delivery = parameter(1 / T, nonnegative=True)
    activation = parameter(2 / T, nonnegative=True)
    closure = parameter(1 / T, nonnegative=True)
    passage = parameter(0.1 / (U * T), nonnegative=True)
    _signal = signal * (1 + sodium / (sodium + 1 * U))
    _gate = _signal * _signal / (_signal * _signal + 1 * U * U) * lipid / (lipid + 1 * U)
    pair = cycle(rate=association * chain * chain, per_cycle=[spend(2, chain), form(1, dimer)])
    assemble = cycle(rate=association * dimer * dimer, per_cycle=[spend(2, dimer), form(1, transit)])
    deliver = flow(source=transit, target=closed, rate=delivery * transit)
    activate = flow(source=closed, target=opened, rate=activation * closed * _gate)
    close = flow(source=opened, target=closed, rate=closure * opened)
    efflux = flow(source=inside, target=outside, rate=passage * opened * inside, publish_total=True)


chain, dimer, transit, closed, opened = (
    cell.stock(cytosol, "girk2_" + state, U) for state in ("chain", "dimer", "transit", "closed", "open")
)
channel = GIRK2Pulse(chain=chain, dimer=dimer, transit=transit, closed=closed, opened=opened,
                     signal=partner, lipid=pip2, sodium=sodium_in, inside=potassium_in, outside=potassium_out)
parts: tuple[Component, ...] = (channel,)
# Supply chain pulse explicitly. One delivered channel retains four chain units.
start: dict[Stock, Quantity] = {stock: 0 * U for stock in (chain, dimer, transit, closed, opened)}
