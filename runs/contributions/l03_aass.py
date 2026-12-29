"""Matrix lysine partition in an illustrative liver-like enzyme cohort.

R03 Q9UDR5 738710, 738716, 738725. Use reverse RHEA:19373 and
forward RHEA:24520, with water and protons buffered. PMID 235294
partially purified human liver reductase gave Km values of 1.5 mM lysine,
1 mM 2-oxoglutarate and 80 micromolar NADPH. Assume 100 micromolar/U
locally as for FAHD1. Independent saturation factors approximate the
joint rate. Both domains read the same active bifunctional protein.

R-HSA-70925 AASS tetramer. Reactome curates a homotetramer from
PMID 6434529, the purified bifunctional liver enzyme. Both the
reductase and the dehydrogenase step use the assembled enzyme, so
the active unit is now built from four imported chains instead of
being supplied whole. Chain supply then limits saccharopine and
allysine formation, more steeply than in proportion, and leaves
matrix lysine for KARS1 charging. No free-chain activity is
assumed. Niu PMID 35579278 EV2 Tab3 row 9823: 1.03e6 copies per
hepatocyte, not mapped to U. Mathieson PMID 29449567 Data 2 row 12,
180.266 and 188.477 h, is not applied. The borrowed 20 T clock is
kept so the default is unchanged. Implemented, not executed.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend,
)
from runs.contributions.l03_ears2 import glutamate
from runs.contributions.l03_oxidation import nad, nadh
from runs.contributions.l03_p5cs import nadp, nadph
from runs.contributions.l03_rars2 import amp, ppi
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_m
from runs.contributions.l10_idh3 import alpha_ketoglutarate
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SaccharopinePath(Component):
    source = (
        "Q9UDR5. Assume one turnover/T at reductase saturation and comparable "
        "dehydrogenase activity at unit pools. Allocate lysine and NADPH "
        "proportionally with synthetic 2/T availability as for matrix CoA."
    )
    enzyme: Stock = reads_amount(U)
    lys: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    glu: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    oxidation = parameter(1 / (U * U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    lys_access = share(lys, capacity=limit * lys, grant=proportional)
    donor_access = share(donor, capacity=limit * donor, grant=proportional)
    condense = cycle(
        rate=turnover * enzyme * lys / (lys + 15 * U) * keto / (keto + 10 * U)
        * donor / (donor + 0.8 * U),
        per_cycle=[spend(1, lys), spend(1, keto), spend(1, donor),
                   form(1, intermediate), form(1, spent)], publish_extent=True,
    )
    cleave = cycle(
        rate=oxidation * enzyme * intermediate * oxidized,
        per_cycle=[spend(1, intermediate), spend(1, oxidized),
                   form(1, reduced), form(1, glu), form(1, aldehyde)], publish_extent=True,
    )


class LysCharging(Component):
    source = (
        "PMID 10952987 human mitochondrial KARS1 isoform. Follow one round "
        "of charging using the illustrative RARS2 scale. No unloading in this pulse."
    )
    enzyme: Stock = reads_amount(U)
    lys: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    amp_out: Stock = reads_amount(U)
    ppi_out: Stock = reads_amount(U)
    activity = parameter(0.1 / (U * U * U * T), nonnegative=True)
    charge = cycle(
        rate=activity * enzyme * lys * free * atp,
        per_cycle=[spend(1, lys), spend(1, free), spend(1, atp),
                   form(1, charged), form(1, amp_out), form(1, ppi_out)], publish_extent=True,
    )


class Tetramerization(Component):
    source = (
        "Assumed. Four chains per tetramer in one lumped step, second "
        "order in free chain at 1/(U T), a rate-limiting encounter "
        "followed by fast closure. No dissociation of a closed "
        "tetramer. Dimer intermediates are not resolved."
    )
    chain: Stock = reads_amount(U)
    tetramer: Stock = reads_amount(U)
    joining = parameter(1 / (U * T), nonnegative=True)
    build = cycle(rate=joining * chain * chain,
                  per_cycle=[spend(4, chain), form(1, tetramer)], publish_extent=True)


# Rest point, arithmetic in U and T. Tetramer loss 0.05/T at 1 U needs
# 0.05 U/T of tetramers, so free chain rests at its square root,
# 0.223607 U. Supply is four per tetramer plus the free loss:
# 0.2 + 0.0111803 = 0.2111803 U/T. Replaces the direct supply of
# active enzyme. Absorbs translation, import and processing.
# No Translation makes AASS.
chain = cell.stock(matrix, "free_aass_chain", U)
active = cell.stock(matrix, "active_aass", U)
lysine = cell.stock(matrix, "lysine", U)
saccharopine = cell.stock(matrix, "saccharopine", U)
allysine = cell.stock(matrix, "allysine", U)
kars = cell.stock(matrix, "active_kars1", U)
free = cell.stock(matrix, "trna_lys", U)
charged = cell.stock(matrix, "lysyl_trna", U)
path = SaccharopinePath(enzyme=active, lys=lysine, keto=alpha_ketoglutarate, donor=nadph,
                       spent=nadp, intermediate=saccharopine, oxidized=nad, reduced=nadh,
                       glu=glutamate, aldehyde=allysine)
charging = LysCharging(enzyme=kars, lys=lysine, free=free, charged=charged,
                       atp=atp_m, amp_out=amp, ppi_out=ppi)
parts: tuple[Component, ...] = (
    path, charging,
    Tetramerization(chain=chain, tetramer=active).named("l03b_aass_tetramer_assembly"),
    Access(pool=chain).named("l03b_free_aass_chain_access"),
    synthesis(chain, 0.2111803 * U / T, source="Balance 1 U tetramers and free chain loss."),
    degradation(chain, 0.05 / T, source="Assumed 20 T mean life of an unassembled chain."),
    degradation(active, 0.05 / T, source="Borrow illustrative 20 T PDK4 lifetime."),
    synthesis(kars, 0.05 * U / T, source="Assume steady matrix delivery of KARS1."),
    degradation(kars, 0.05 / T, source="Borrow illustrative 20 T RARS2 lifetime."),
)
# Supply lysine with an IDH3 isocitrate pulse to compare both destinations.
# Only newly made products are counted. The reference has no added lysine.
start: dict[Stock, Quantity] = {
    active: 1 * U, chain: 0.223607 * U, lysine: 0 * U, saccharopine: 0 * U,
    allysine: 0 * U, kars: 1 * U, free: 1 * U, charged: 0 * U,
}
