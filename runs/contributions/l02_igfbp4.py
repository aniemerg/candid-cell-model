"""P22692. Can mature IGF2 alter free IGF1 after SYT10 release?

Mol Endocrinol 21 (2007) 1246-1257 Table 1, intact IGFBP4 Kd
4.5 nM for IGF1 and 0.2 nM for IGF2. Preserve their ratio by
assuming common on-rates. PMID 17249697 supports IGF-dependent
PAPP-A cleavage and greater activation with IGF2. Use affinity
alone to bias recruitment. Free IGFBP4 cleavage, residual fragment
binding and ALS omitted. Choose an extracellular mature IGF2 pulse,
keeping the preproprotein distinct. No direct IGF2 receptor signal
is included in this carrier comparison.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_bgn import ProteoglycanRetention
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_syt10 import released
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class FourthCarrier(ProteoglycanRetention):
    source = "Borrow IGFBP5 unit binding and 4 T dwell for IGF1. Scale off-rate by Kd."


class CarrierCleavage(Component):
    source = (
        "One available site of active extracellular PAPP-A commits "
        "one loaded carrier. Assume unit encounter and 1 T hydrolysis. "
        "Buffer water and group both fragments as a set."
    )
    enzyme: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    fragments: Stock = reads_amount(U)
    bind = parameter(1 / (U * T), nonnegative=True)
    cut = parameter(1 / T, nonnegative=True)
    engage = cycle(rate=bind * enzyme * loaded, per_cycle=[move(1, loaded, held), spend(1, enzyme)])
    liberate = cycle(rate=cut * held, per_cycle=[
        move(1, held, fragments), form(1, ligand), form(1, enzyme),
    ], publish_extent=True)


carrier, second, sites, fragments, one, two, first_bound, second_bound = states = tuple(
    cell.stock(cytosol, "outside_" + name, U) for name in (
        "igfbp4", "mature_igf2", "active_pappa_sites", "igfbp4_fragment_sets",
        "igf1_igfbp4", "igf2_igfbp4", "pappa_igf1_igfbp4", "pappa_igf2_igfbp4",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=carrier).named("igfbp4_access"),
    Access(pool=sites).named("pappa_access"),
    synthesis(sites, 0 * U / T, source="Optional local active PAPP-A delivery."),
    degradation(sites, 0.05 / T, source="Assume 20 T free lifetime as for matrix proteases."),
)
for label, ligand, loaded, held, kd in (
    ("igf1", released, one, first_bound, 4.5),
    ("igf2", second, two, second_bound, 0.2),
):
    parts += (
        Access(pool=loaded).named(label + "_igfbp4_access"),
        FourthCarrier(core=carrier, partner=ligand, bound=loaded,
                      off=(0.25 * kd / 4.5) / T).named(label + "_igfbp4_bind"),
        CarrierCleavage(enzyme=sites, loaded=loaded, held=held, ligand=ligand,
                        fragments=fragments).named(label + "_igfbp4_cut"),
    )
# Vary IGF2 at fixed IGFBP4 and compare IGF1R activation. Count both
# loaded and held toward each ligand, held toward protease sites,
# and all four plus free carrier and fragment sets toward IGFBP4.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
