"""R03 P15428 179287-91, 179301-2 and 179328 (IDA). Follow a short
intracellular PGE2 pulse. PMID 170102, enzyme purified from human placenta,
reports Km 1 micromolar PGE2 and 44 micromolar NAD+. Assume a local scale
of 100 micromolar per U for both, with buffered protons. Keep the pulse
well below reported 15-keto product inhibition scales (70-150 micromolar).
Ignore reverse flux and subsequent product reduction over this window.
"""

from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l06_ldh4 import nad, nadh
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ProstaglandinOxidation(Component):
    source = (
        "P15428 GO:0016404. Approximate joint occupancy with independent "
        "saturation factors. At unit enzyme assume capacity to process "
        "one starting pulse per T at saturation. No placental rate scaling."
    )
    enzyme: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    turnover = parameter(0.01 / T, nonnegative=True)
    convert = cycle(
        rate=turnover * enzyme * lipid / (lipid + 0.01 * U) * oxidized / (oxidized + 0.44 * U),
        per_cycle=[spend(1, lipid), spend(1, oxidized), form(1, keto), form(1, reduced)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_hpgd", U)
pge2 = cell.stock(cytosol, "pge2", U)
keto = cell.stock(cytosol, "15_keto_pge2", U)
oxidation = ProstaglandinOxidation(enzyme=active, lipid=pge2, keto=keto, oxidized=nad, reduced=nadh)
# HPGD forms a 2-chain enzyme. Mature HPGD counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
hpgd_assembly = homomer(
    "HPGD", cytosol, active, ((1, 1, 2),),
    particles=False, association=1 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.05 / T,
    source=("UniProtKB P15428 (HPGD), RHEA:11876. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
supply = synthesis(hpgd_assembly.chain, 0.05 * U / T, source="Assume steady supply of competent HPGD.")
loss = degradation(active, 0.05 / T, source="Borrow illustrative 20 T cytosolic ARG1 lifetime.")
parts: tuple[Component, ...] = (oxidation, supply, loss)
# Synthetic pulse at the assumed PGE2 half-saturation amount.
start: dict[Stock, Quantity] = {active: 1 * U, pge2: 0.01 * U, keto: 0 * U}
parts = (*parts, *hpgd_assembly.parts)
start.update(hpgd_assembly.start)
