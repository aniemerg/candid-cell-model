"""Optional apical BASIC cohort in a bile-exposed epithelium.

Use a free DCA pulse without the sensory receptor cohort. Compare
Na/K ATPase extent after starting with more external than internal
Na. Include both sodium pools. DCA gates without net consumption.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l09_mrgprx4 import dca
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class BileSensitivePassage(Component):
    source = (
        "Q9NY37 RHEA:34963. PMID 22735174 bile duct localization, "
        "PMID 23842738 human channel electrophysiology and PMC4048340 "
        "DCA response. Track sodium component only. Assume equal volumes, "
        "zero voltage, fixed divalent ion background and dilute channels. "
        "Use illustrative 1 U DCA half response and saturated 0.5/T "
        "exchange at unit channel. Rat HDCA potency is ligand and species "
        "specific and the bath volume is unknown."
    )
    channel: Stock = reads_amount(U)
    bile: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    half = parameter(1 * U, within=(0.001, 1000))
    passage = parameter(0.5 / (U * T), nonnegative=True)
    _effective = passage * channel * bile / (half + bile)
    entry = flow(source=outside, target=inside, rate=_effective * outside, publish_total=True)
    exit_cell = flow(source=inside, target=outside, rate=_effective * inside, publish_total=True)


channel = cell.stock(cytosol, "apical_asic5_channels", U)
parts: tuple[Component, ...] = (
    BileSensitivePassage(channel=channel, bile=dca, inside=sodium_in, outside=sodium_out),
    # The free channel pool is now spent by the retirement below and by
    # the stomatin contact of l08_asic5_stomatin, so the two draws need
    # one published split, declared here with the stock.
    Access(pool=channel).named("apical_asic5_channel_access"),
    synthesis(channel, 0 * U / T, source="Optional preassembled channel pulse."),
    degradation(channel, 0.1 / T, source="Borrow illustrative 10 T membrane lifetime from ATP11B."),
)
start: dict[Stock, Quantity] = {channel: 0 * U}
