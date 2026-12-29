"""Optional ciliated context. The default adds no ciliary cohort.

CPX-5001 Description and roster, ECO:0000353. Track preassembled 1:1:1
CPLANE equivalents, accessory partners implicit. Toriyama et al. (2016)
PMCID PMC4978421, Fig. 7 and Supplementary Fig. 5, Xenopus multiciliated
cells, motivates selective peripheral recruitment. Core IFT-A can still
localize independently. Do not count peripheral material as intact trains.

All rates assumed in arbitrary U,T. With unit inputs the two sequential
steps each take order one T, so both are visible in the four-T comparison.
No conversion of experimental fluorescence to molecules or human kinetics.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.destinations import filament
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BasalPositioning(Component):
    source = (
        "PMID 23685253, Xenopus live imaging links internal actin organization "
        "to basal body migration. Use bulk polymer as an uncertain proxy for "
        "local positioning support. Pool docking of CPLANE-bearing bodies "
        "and access to the apical base into one transfer. No direct binding "
        "of CPLANE to ACTB inferred. Assume stable positioning over this run."
    )
    tracks: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    basal: Stock = reads_amount(U)
    positioning = parameter(1 / (U * T), nonnegative=True)
    dock = flow(source=mobile, target=basal, rate=positioning * tracks * mobile)


class PeripheralRecruitment(Component):
    source = (
        "CPX-5001 Description, PMID 27158779. Assume independent recruitment "
        "opportunities proportional to basal CPLANE, nonlimiting core sites "
        "and pooled return slower than loading at unit basal supply."
    )
    basal: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    localized: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    recycling = parameter(0.25 / T, nonnegative=True)
    load = flow(source=available, target=localized, rate=capture * basal * available,
                publish_total=True)
    unload = flow(source=localized, target=available, rate=recycling * localized,
                  publish_total=True)


mobile = cell.stock(cytosol, "cplane_mobile", U)
basal = cell.stock(cytosol, "cplane_basal", U)
available = cell.stock(cytosol, "ift_a_peripheral_available", U)
localized = cell.stock(cytosol, "ift_a_peripheral_basal", U)
position = BasalPositioning(tracks=filament, mobile=mobile, basal=basal)
recruit = PeripheralRecruitment(basal=basal, available=available, localized=localized)
parts: tuple[Component, ...] = (position, recruit)
start: dict[Stock, Quantity] = {s: 0 * U for s in (mobile, basal, available, localized)}
