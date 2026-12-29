"""Q5HYA8. PMID 22121117 supports direct meckelin-filamin A
interaction and a role in basal body positioning. In polarized
epithelium interpret the migfilin-accessible filamin sites as FLNA
able to exchange with the apical pool. Keep FLNB and FLNC separate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.destinations import filament
from runs.contributions.l01_migfilin import filamin
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_cplane import mobile, basal
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ApicalPositioning(Component):
    source = (
        "Assume one FLNA contact per apical TMEM67, with 1 T unit "
        "capture and 2 T residence. Localized filamin is unavailable "
        "to migfilin. Assume each unit adds one basal positioning rate "
        "at unit ACTB. Keep the CCDC15 ceiling. No CPLANE binding or "
        "consumption of actin by positioning inferred."
    )
    apical: Stock = reads_amount(U)
    linker: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    tracks: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    basal: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    positioning = parameter(1 / (U * U * T), nonnegative=True)
    dock = cycle(rate=capture * apical * linker,
                 per_cycle=[move(1, apical, bound), spend(1, linker)])
    detach = cycle(rate=off * bound,
                   per_cycle=[move(1, bound, apical), form(1, linker)])
    deliver = flow(source=mobile, target=basal, rate=positioning * bound * tracks * mobile,
                   publish_total=True)


apical = cell.stock(cytosol, "apical_meckelin", U)
bound = cell.stock(cytosol, "apical_meckelin_flna", U)
parts: tuple[Component, ...] = (
    Access(pool=filamin).named("shared_filamin_a_access"),
    ApicalPositioning(apical=apical, linker=filamin, bound=bound, tracks=filament,
                      mobile=mobile, basal=basal),
)
# At matched FLNA compare integrin bridges and peripheral IFT-A loading
# under unsaturated positioning. Include bound in both partner totals.
start: dict[Stock, Quantity] = {apical: 0 * U, bound: 0 * U}
