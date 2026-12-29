"""Q16478. ER-retained GluK5 leaves only in 2:2 receptors with GluK2.

GO:0015277, PMID 1321949 (human clone in COS cells): high-affinity
kainate binding and no channel from the subunit alone. PMID 12878702:
homomers stay in the ER until a partner shields the retention signal.
PMID 22509486: surface GluK2/GluK5 counts 2:2. PMID 22114280
(HEK-293T): occupancy of the high-affinity GluK5 sites opens the
channel, occupancy of the low-affinity GluK2 sites desensitizes it,
so low glutamate gives a current that does not desensitize.

GluK5 enters as an optional ER chain and draws the l01_kainate ER
GluK2 pool against the GluK2/4 route and GluK2 homomers. Each pair
holds one of each chain, each later state two of each and one COPII
slot while loaded. Compare the other two receptor cohorts, sodium
entry and pump turnover across GluK5 supply at low and high external
glutamate. Glutamate is read as a nondepleted signal as in l03_grik2.
Sodium only under fixed inward drive, no voltage, calcium or
potassium. Implemented without execution, illustrative U,T scale.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions import l11_copii as coat
from runs.contributions.l01_kainate import k2
from runs.contributions.l06_gluk import glutamate
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GluK25Receptor(Component):
    source = (
        "Borrowed: l01_kainate heterodimer pairing 0.5/(U T) and "
        "dimer-of-dimers completion 0.25/(U T), l03_grik2 opening 2/T, "
        "desensitization 4/T, recovery 0.5/T, 0.1/(U T) sodium flux "
        "and its 1 U half point, used here for the GluK2 sites. "
        "Assumed: GluK5 sites half occupied at 0.1 U. PMID 22114280 "
        "reports far higher glutamate sensitivity than GluK2 homomers "
        "without a value in the abstract. Assumed: channels close at "
        "1/T as GluK5 sites empty, slower than opening. No conversion "
        "of ms to T and no measured rate is transferred."
    )
    partner: Stock = reads_amount(U)
    chain: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    pairing = parameter(0.5 / (U * T), nonnegative=True)
    completion = parameter(0.25 / (U * T), nonnegative=True)
    activation = parameter(2 / T, nonnegative=True)
    closing = parameter(1 / T, nonnegative=True)
    decay = parameter(4 / T, nonnegative=True)
    recovery = parameter(0.5 / T, nonnegative=True)
    conductance = parameter(0.1 / (U * T), nonnegative=True)
    # Both half points stay positive, so no divisor reaches zero.
    sensitive = parameter(0.1 * U, within=(0.001, 1000))
    insensitive = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(rate=pairing * partner * chain,
                 per_cycle=[spend(1, partner), spend(1, chain), form(1, pair)])
    join = cycle(rate=completion * pair * pair,
                 per_cycle=[spend(2, pair), form(1, assembled)], publish_extent=True)
    gate = flow(source=closed, target=opened,
                rate=activation * closed * ligand / (ligand + sensitive))
    close = flow(source=opened, target=closed,
                 rate=closing * opened * sensitive / (ligand + sensitive))
    desensitize = flow(source=opened, target=inactive,
                       rate=decay * opened * ligand / (ligand + insensitive))
    reset = flow(source=inactive, target=closed, rate=recovery * inactive)
    enter = flow(source=outside, target=inside, rate=conductance * opened * outside,
                 publish_total=True)


k5 = cell.stock(cytosol, "er_gluk5", U)
pair, er, loaded, outbound, golgi, closed, opened, inactive = stages = tuple(
    cell.stock(cytosol, "gluk25_" + stage, U)
    for stage in ("pair", "tetramer", "loaded", "outbound", "golgi", "closed", "open", "inactive")
)
parts: tuple[Component, ...] = (
    GluK25Receptor(partner=k2, chain=k5, pair=pair, assembled=er, closed=closed,
                   opened=opened, inactive=inactive, ligand=glutamate,
                   outside=sodium_out, inside=sodium_in).named("l08b_grik5_receptor"),
    coat.Budding(cargo=er, capacity=coat.free, loaded=loaded, outbound=outbound,
                 arrived=golgi).named("l08b_grik5_export"),
    coat.SurfaceDelivery(arrived=golgi, exposed=closed).named("l08b_grik5_delivery"),
    # Pairing and loss both draw on the retained chain. The GluK2 policy
    # stays with l03_grik2.
    Access(pool=k5).named("l08b_grik5_chain_access"),
    synthesis(k5, 0 * U / T, source="Optional ER chain supply, no message modeled."),
    degradation(k5, 0.1 / T, source=(
        "PMID 12878702 retained homomers are not misfolded. Assume a "
        "10 T lifetime for unpaired chains, assembled forms protected.")),
)
# Empty by default. Needs supplied GluK5 and the optional ER GluK2 pulse.
start: dict[Stock, Quantity] = {s: 0 * U for s in (k5, *stages)}
