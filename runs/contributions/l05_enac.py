"""Optional epithelial sodium entry feeds the existing Na/K pump.

R03 P51168 GO:0015280 rows 294770/900343 are inferred. Use measured
extracellular sodium self-inhibition instead of inventing an agonist.
Human ENaC cryo-EM (PMC6197857) supports one alpha, beta and gamma.
Supply beta alongside the fixed partner pulse to enable entry, or leave
beta absent for the reference. Compare pump ATP use and summed bath and
cell Na. Each retired channel removes one equivalent of each subunit.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class EpithelialChannel(Component):
    source = (
        "PMC2613628, human ENaC in oocytes at pH 7.4: half inhibition "
        "44.9 mM and maximal fractional inhibition 0.57. Assume 3 U bath "
        "corresponds locally to 135 mM and use a unit Hill slope. Equal "
        "effective volumes and zero voltage as a limiting passive case. "
        "Set permeability for 1 U channel to move 10% per T before gating. "
        "Assembly includes trafficking with a unit-cohort 1/T initial hazard."
    )
    a: Stock = reads_amount(U)
    b: Stock = reads_amount(U)
    g: Stock = reads_amount(U)
    channel: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    assembly = parameter(1 / (U * U * T), nonnegative=True)
    permeability = parameter(0.1 / (U * T), nonnegative=True)
    _half = (44.9 / 45) * U
    _gate = (_half + 0.43 * outside) / (_half + outside)
    _rate = permeability * channel * _gate
    deliver = cycle(
        rate=assembly * a * b * g,
        per_cycle=[spend(1, a), spend(1, b), spend(1, g), form(1, channel)],
        publish_extent=True,
    )
    entry = flow(source=outside, target=inside, rate=_rate * outside, publish_total=True)
    exit_na = flow(source=inside, target=outside, rate=_rate * inside, publish_total=True)


alpha = cell.stock(cytosol, "scnn1a_ready", U)
beta = cell.stock(cytosol, "scnn1b_ready", U)
gamma = cell.stock(cytosol, "scnn1g_ready", U)
active = cell.stock(cytosol, "surface_enac_abg", U)
transport = EpithelialChannel(a=alpha, b=beta, g=gamma, channel=active,
                              inside=sodium_in, outside=sodium_out)
supply = synthesis(beta, 0 * U / T, source="Optional beta arrival into one stable partner cohort.")
loss = degradation(active, 0.1 / T, source="Assume 10 T mean residence as for Na/K pump.")
parts: tuple[Component, ...] = (transport, supply, loss)
start: dict[Stock, Quantity] = {alpha: 1 * U, beta: 0 * U, gamma: 1 * U, active: 0 * U}
