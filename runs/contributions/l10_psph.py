"""Transfer phosphoserine into ordinary cytosolic seryl-tRNA.

P78330 GO:0036424. PMID 38278334 studied human PSP with Mg and serine.
Assume near-saturating Mg and omit product inhibition in a low-serine
pulse given weak pathway-level sensitivity. Human UniProt P49591 SARS1
motivates pooled activation and transfer to tRNA(Ser), distinct from
the selenocysteine precursor in l04_pstk. Water and protons implicit.
Serine also feeds SHMT1 and ASCT1 through existing allocation.
"""

from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l05_dtd1 import amp, ppi
from runs.contributions.l06_asct1 import serine
from runs.contributions.l10_exchange import atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l10_phgdh import phosphoserine
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SerineDelivery(Component):
    source = (
        "Assume one T mean hydrolysis time at 1 U active phosphatase. "
        "Borrow effective charging scale from l05_dtd1 at unit substrates."
    )
    phosphatase: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    hydrolysis = parameter(1 / (U * T), nonnegative=True)
    charging = parameter(2 / (U * U * U * T), nonnegative=True)
    release = cycle(
        rate=hydrolysis * phosphatase * substrate,
        per_cycle=[spend(1, substrate), form(1, amino), form(1, phosphate)],
        publish_extent=True,
    )
    charge = cycle(
        rate=charging * ligase * amino * free * atp,
        per_cycle=[spend(1, free), spend(1, amino), spend(1, atp),
                   form(1, charged), form(1, amp), form(1, ppi)],
        publish_extent=True,
    )


psph = cell.stock(cytosol, "active_psph", U)
sars1 = cell.stock(cytosol, "active_sars1", U)
free = cell.stock(cytosol, "free_trna_ser", U)
charged = cell.stock(cytosol, "seryl_trna_ser", U)
path = SerineDelivery(phosphatase=psph, ligase=sars1, substrate=phosphoserine, amino=serine,
                      phosphate=phosphate_c, free=free, charged=charged, atp=atp_c, amp=amp, ppi=ppi)
# PSPH forms a 2-chain enzyme. Mature PSPH counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
psph_assembly = homomer(
    "PSPH", cytosol, psph, ((1, 1, 2),),
    particles=False, association=1 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.025 / T,
    source=("UniProtKB P78330 (PSPH), RHEA:21208. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
parts: tuple[Component, ...] = (
    path,
    synthesis(psph_assembly.chain, 0.1 * U / T, source="Assume balanced supply of active PSPH."),
    synthesis(sars1, 0.025 * U / T, source="Match effective YARS1 supply scale."),
    degradation(psph, 0.1 / T, source="Assume mean 10 T lifetime."),
    degradation(sars1, 0.1 / T, source="Assume mean 10 T lifetime."),
)
# Synthetic tRNA cohort starts entirely uncharged. Stop at charging.
start: dict[Stock, Quantity] = {psph: 1 * U, sars1: 0.25 * U, free: 0.25 * U, charged: 0 * U}
parts = (*parts, *psph_assembly.parts)
start.update(psph_assembly.start)
