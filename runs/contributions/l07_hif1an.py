"""Nuclear FIH partitions HIF1A away from shared p300.

Q9NWT6 RHEA:54268. PMID 14701857 distinguishes asparaginyl hydroxylation
blocking C-terminal p300 binding from prolyl hydroxylation and turnover.
Count a short optional nuclear HIF1A pulse with accessible activation
domain. No additional degradation signal. Ignore other contacts and
assume p300-bound domains are unavailable until released.

UniProt records 25 µM for 2-oxoglutarate and 100 µM for a 35-residue
HIF1A peptide in PMID 14701857. Separate substrate scales and unknown
full-length affinity preclude translating that ratio into stock units.
Use independent illustrative half responses. Buffer oxygen and iron,
with rapid carbon exchange as for KDM4A. Compare equal HIF1A pulses
at fixed total p300 with different active FIH supply. Each hydroxylated
unit consumes one keto acid and leaves p300 available to RORA or ESR1.
"""
from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions import l03_bbox1 as carbon
from runs.contributions.l07_auts2 import p300
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class FIH(Component):
    source = "PMID 14701857. Assume 0.5/T turnover at saturation, separable 1 U half responses."
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    succinate: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    turnover = parameter(0.5 / T, nonnegative=True)
    oxidize = cycle(
        rate=turnover * enzyme * (substrate / (1 * U + substrate)) * (keto / (1 * U + keto)),
        per_cycle=[move(1, substrate, product), move(1, keto, succinate), form(1, gas)],
        publish_extent=True,
    )


class HIFCoactivation(BAF45Binding):
    source = "PMID 12042299. Match the assumed p300 exchange scale of 1/(U T) and 2 T residence."


fih = cell.stock(nucleus, "active_hif1an", U)
alpha = cell.stock(nucleus, "hif1a_available", U)
bound = cell.stock(nucleus, "hif1a_p300", U)
modified = cell.stock(nucleus, "hif1a_hydroxy_asn", U)
start: dict[Stock, Quantity] = {fih: 1 * U, alpha: 0 * U, bound: 0 * U, modified: 0 * U}
# HIF1AN forms a 2-chain enzyme. Mature HIF1AN counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
hif1an_assembly = homomer(
    "HIF1AN", nucleus, fih, ((1, 1, 2),),
    particles=False, association=0.5 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.05 / T,
    source=("UniProtKB Q9NWT6 (HIF1AN), RHEA:54268, oligomer inferred by similarity. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
parts: tuple[Component, ...] = (
    synthesis(hif1an_assembly.chain, 0.1 * U / T, source="Assume translation and import to replace 1 U over 10 T."),
    degradation(fih, 0.1 / T, source="Assume a 10 T mean nuclear lifetime."),
    RemodelerAccess(pool=alpha).named("hif1a_access"),
    FIH(enzyme=fih, substrate=alpha, product=modified,
        keto=carbon.keto, succinate=carbon.succinate, gas=carbon.gas),
    HIFCoactivation(scaffold=alpha, partner=p300, assembled=bound),
)
parts = (*parts, *hif1an_assembly.parts)
start.update(hif1an_assembly.start)
