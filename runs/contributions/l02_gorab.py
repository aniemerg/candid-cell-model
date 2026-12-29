"""Q5T7V8. Can trans-Golgi enzyme retrieval divert SCYL1 from KDEL cargo?

PMID 30631079 uses a HeLa ST6GAL1-HRP localization reporter. Apply
that trafficking interpretation to mature enzyme drifting out of
reach of its substrates into the TGN. Let a stable GORAB domain
bind a SCYL1 oligomer and sample the gamma2 coatomer and ARF4
combination of l12_scyl1. Isoform choice and one set per domain
are hypotheses. Hold the scaffold at the membrane on uncoating.
Lump retrograde fusion with return and omit persistent missorting.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l02_bgn import ProteoglycanRetention
from runs.contributions.l02_qsox1 import active as enzyme
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_scyl1 import ScylSorting, factor, coat, active, inactive, phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DomainCapture(ProteoglycanRetention):
    source = "Match SCYL1 unit capture and 2 T escape for reversible domain occupancy."


class ST6Displacement(Component):
    source = "Assume 10 T residence before drift, half the mean active lifetime."
    cisterna: Stock = reads_amount(U)
    tgn: Stock = reads_amount(U)
    drift = parameter(0.1 / T, nonnegative=True)
    advance = flow(source=cisterna, target=tgn, rate=drift * cisterna, publish_total=True)


domain, recruited, held, displaced, loaded = states = tuple(cell.stock(cytosol, name, U) for name in (
    "trans_golgi_gorab_domains", "gorab_scyl1", "gorab_scyl1_copg2_arf4",
    "tgn_displaced_st6gal1", "gorab_scyl1_copg2_arf4_st6gal1",
))
parts: tuple[Component, ...] = (
    *(Access(pool=pool).named("gorab_" + suffix) for pool, suffix in (
        (domain, "access"), (recruited, "scyl1_access"), (held, "coat_access"),
        (coat, "copg2_access"), (enzyme, "st6gal1_access"),
    )),
    DomainCapture(core=domain, partner=factor, bound=recruited, off=0.5 / T),
    ST6Displacement(cisterna=enzyme, tgn=displaced),
    ScylSorting(factor=recruited, coat=coat, arf=active, held=held, cargo=displaced, loaded=loaded,
                returned=enzyme, reset=inactive, pi=phosphate_c).named("gorab_retrieve"),
    synthesis(domain, 0 * U / T, source="Conditional insertion of competent domain sets."),
    degradation(domain, 0.05 / T, source="Borrow free SCYL1 20 T residence."),
)
# Compare alpha2,6 capping and KDEL retrieval across GORAB pulses.
# Count recruited, held and loaded toward both scaffolds, last two
# toward coat and GTP-ARF4, loaded and displaced toward ST6GAL1.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
