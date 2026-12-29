"""MAR03022. doi:10.1038/s41392-022-01280-9, purified human
ABCD1 ATPase responds to C26:0-CoA but not free acid. Use the
full-length basal ATP Km 279 µM as a proxy at assumed 1 mM/U.
Resolve inward ATP-driven delivery. Count net ester movement per GEM
as in l06_thca_entry, leaving cleavage and reactivation unresolved.
Assume one ATP per ester, with buffered protons and water.

MAR06596. PMID 21145416 supports C24:0 and C26:0 processing
by human ABCD1 in complementation studies. Use the same dimer
for both substrates without requiring ABCD2. Assume equal apparent
affinity and net ester delivery across the membrane. Compare CERS2
and ELOVL1 use with direct C24 entry versus C26 shortening.
Count one ATP and one transferred CoA per net C24 delivery and
keep the free ACOT8 product separate.

Compare ELOVL4 C28 formation and peroxisomal peroxide production
at equal cytosolic C26 input with varying ABCD1. One CoA travels
per C26, then 26 = 24 + 2 on shortening or 26 + 2 = 28 on ER
elongation after malonyl decarboxylation.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l05_catalase import peroxisome
from runs.contributions.l05_elovl1 import c24 as er_c24
from runs.contributions.l06_c26 import c26, c24
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_elovl4 import chain
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class VeryLongImport(Component):
    source = (
        "Assume 1 U substrate midpoint and 1/T saturated rate per "
        "membrane dimer. Basal ATPase does not measure cargo flux."
    )
    dimer: Stock = reads_amount(U)
    outer: Stock = reads_amount(U)
    inner: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    km = parameter(0.279 * U, within=(0.001, 1000))
    half = parameter(1 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    capture = cycle(rate=turnover * dimer * outer / (half + outer) * atp / (km + atp),
                    per_cycle=[move(1, outer, inner), move(1, atp, adp), form(1, pi)],
                    publish_extent=True)


class SaturatedImport(VeryLongImport):
    source = "One common ATP and acyl occupancy for C24:0 and C26:0."
    short: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    _scale = VeryLongImport.turnover * VeryLongImport.dimer / (
        VeryLongImport.half + VeryLongImport.outer + short
    ) * VeryLongImport.atp / (VeryLongImport.km + VeryLongImport.atp)
    capture = cycle(
        rate=_scale * VeryLongImport.outer,
        per_cycle=[move(1, VeryLongImport.outer, VeryLongImport.inner),
                   move(1, VeryLongImport.atp, VeryLongImport.adp), form(1, VeryLongImport.pi)],
        publish_extent=True,
    )
    capture_c24 = cycle(
        rate=_scale * short,
        per_cycle=[move(1, short, product), move(1, VeryLongImport.atp, VeryLongImport.adp),
                   form(1, VeryLongImport.pi)], publish_extent=True,
    )


active = cell.stock(peroxisome, "active_abcd1_dimer", U)
parts: tuple[Component, ...] = (
    SaturatedImport(dimer=active, outer=chain, inner=c26, short=er_c24, product=c24,
                     atp=atp_c, adp=adp_c, pi=phosphate_c),
    Access(pool=chain).named("cytosolic_hexacosanoyl_access"),
    synthesis(active, 0.05 * U / T, source="Assume membrane assembly maintains unit dimers."),
    degradation(active, 0.05 / T, source="Assume 20 T active residence."),
)
start: dict[Stock, Quantity] = {active: 1 * U}
