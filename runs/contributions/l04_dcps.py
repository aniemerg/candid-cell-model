"""Resolve residual cap fate within the existing message clearance flux.

R03 CPX-26632 Description and roster (ECO:0000353) place Q96C86 dimers
after 3' to 5' digestion. The current MessageDecay.clear routes both
cohorts into pooled fragments. Assume a quarter of those clearances leave
one short capped residual substrate. The split is unknown and adjustable.
Account for that part of the fragment boundary without withdrawing another
RNA. This relies on clearance being the sole unthrottled inactive RNA exit.

Track active cytosolic dimers, with supply pooling translation, assembly
and localization. Human DcpS shuttling (PMC2390800, Fig 1) motivates
restricting this pool to its accessible fraction. Human structures
(PMID 15068804) support one productive site at a time. Use a single
saturating flux, linear at low substrate as suggested by binding-limited
single turnover (PMC2423256), omitting second-site effects. Assume 1/T
turnover, half capacity at 1 U and renewal tenfold slower, chosen relative
to 0.5/T RNA clearance. No conversion to concentrations or seconds.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, external, flow, form, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CapScavenging(Component):
    source = "CPX-26632 Description. One methylated GMP and one diphosphate remnant per hydrolysis."
    actb: Stock = reads_amount(U)
    aldh2: Stock = reads_amount(U)
    caps: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    m7gmp: Stock = reads_amount(U)
    remnant: Stock = reads_amount(U)
    fraction = parameter(0.25, within=(0, 1))
    turnover = parameter(1 / T, nonnegative=True)
    residual = flow(
        source=external("rna_fragments"), target=caps,
        rate=fraction * (tr.actb_decay.clearance * actb + tr.aldh2_decay.clearance * aldh2),
        publish_total=True,
    )
    hydrolyze = cycle(
        rate=turnover * enzyme * caps / (caps + 1 * U),
        per_cycle=[spend(1, caps), form(1, m7gmp), form(1, remnant)],
        publish_extent=True,
    )


dcps = cell.stock(cytosol, "active_dcps_dimers", U)
caps = cell.stock(cytosol, "residual_short_caps", U)
m7gmp = cell.stock(cytosol, "m7gmp", U)
remnant = cell.stock(cytosol, "diphosphate_rna_remnants", U)
scavenge = CapScavenging(
    actb=tr.actb_inactive, aldh2=tr.aldh2_inactive, enzyme=dcps,
    caps=caps, m7gmp=m7gmp, remnant=remnant,
)
supply = synthesis(dcps, 0.1 * U / T, source="Synthetic effective supply in active dimer equivalents.")
loss = degradation(dcps, 0.1 / T, source="Synthetic first-order retirement of active dimers.")
parts: tuple[Component, ...] = (scavenge, supply, loss)
# The two tracked RNA cohorts start without cleared fragments.
start: dict[Stock, Quantity] = {dcps: 1 * U, caps: 0 * U, m7gmp: 0 * U, remnant: 0 * U}
