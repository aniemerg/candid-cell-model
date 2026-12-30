"""Cytosolic entry to transsulfuration, ending at the CTH substrate.

Compare 1 U homocysteine with or without CBS activity during an external
serine pulse. Intracellular serine also drives alanine uptake through
l06_asct1.exchange.efflux. Each unit committed to cystathionine retains
one serine skeleton and one homocysteine equivalent.

P35520, PMID 20506325 and UniProt activity regulation.
SAM and SAH can activate CBS. Assume rapid nucleocytosolic
exchange of both signals as in l07_comt. Neither supplies the
sulfur retained from homocysteine. Use one shared denominator for
alternative regulatory states without asserting physical site
identity. Assume 1 U for SAM and 4 U for SAH. Use a
maximum 2-fold SAM response and half the increase for SAH.
The serine and homocysteine constants apply to catalysis. They
provide no calibration of regulatory occupancy.
Regulatory binding is rapid. Neglect sequestration of the signal.
The original enzyme inventory and reaction balances are retained.
"""

from runs.contributions.l07_kmt2a import sah as feedback_sah
from runs.contributions.l07_kmt2a import sam as feedback_sam
from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l06_asct1 import serine
from runs.contributions.l06_cth import cystathionine
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SerineCondensation(Component):
    source = (
        "P35520, PMID 20506325 and UniProt activity regulation. Assume rapid regulatory occupancy. "
        "P35520 rows 247918 (IDA) and 248006 (cytosol HDA). PMC3365551 "
        "Table 3, purified full-length recombinant human CBS, apparent "
        "Km 1.41 mM serine and 1.04 mM homocysteine. Borrow at 1 U per "
        "mM as in ASCT1 and assume independent saturation. Effective active "
        "CBS includes PLP. Water is buffered. "
        "Basal turnover gives 0.25 U/T at both midpoints and 1 U CBS, "
        "comparable to ASCT1. Use the shared SHMT1 serine allocation."
    )
    active: Stock = reads_amount(U)
    serine: Stock = reads_amount(U)
    hcy: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    sam: Stock = reads_amount(U)
    sah: Stock = reads_amount(U)
    sam_half = parameter(1 * U, within=(0.0001, 1000))
    sah_half = parameter(4 * U, within=(0.0001, 1000))
    sam_gain = parameter(2, within=(1, 100))
    sah_gain = parameter(1.5, within=(1, 100))
    _sam = sam / sam_half
    _sah = sah / sah_half
    _response = (1 + sam_gain * _sam + sah_gain * _sah) / (1 + _sam + _sah)
    turnover = parameter(1 / T, nonnegative=True)
    condense = cycle(
        rate=turnover * _response * active * serine / (serine + 1.41 * U) * hcy / (hcy + 1.04 * U),
        per_cycle=[spend(1, serine), spend(1, hcy), form(1, product)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_cbs", U)
homocysteine = cell.stock(cytosol, "homocysteine", U)
reaction = SerineCondensation(
    sam=feedback_sam,
    sah=feedback_sah,
    active=active,
    serine=serine,
    hcy=homocysteine,
    product=cystathionine,
)
# CBS forms a 4-chain enzyme. Mature CBS counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
cbs_assembly = homomer(
    "CBS", cytosol, active, ((1, 1, 2), (2, 2, 4)),
    particles=False, association=1 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.01 / T,
    source=("UniProtKB P35520 (CBS), RHEA:10112. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
supply = synthesis(cbs_assembly.chain, 0.05 * U / T, source="Assume balanced supply at 1 U active CBS.")
loss = degradation(active, 0.05 / T, source="Synthetic 20 T lifetime as for ASCT1.")
parts: tuple[Component, ...] = (reaction, supply, loss)
start: dict[Stock, Quantity] = {active: 1 * U, homocysteine: 0 * U}
parts = (*parts, *cbs_assembly.parts)
start.update(cbs_assembly.start)
