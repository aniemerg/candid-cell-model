"""Two phospholipase inputs to cytosolic Ins(1,4,5)P3 phosphorylation.

P27987 224587-8 IDA, RHEA:11020. Preserve the Ins(1,3,4,5)P4 product
identity distinct from ER Ins(1,4,5,6)P4. PMID 26446452 and UniProt
P27987 support Ca/calmodulin activation. Use exchangeable calcium as a
proxy and assume abundant calmodulin. Do not consume regulatory calcium.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l05_bdkrb2 import pip2, dag, ip3
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l12_flt1 import product as phospho_plcg1
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class InositolResponse(Component):
    source = (
        "PMID 9299537 and PLCγ1 EC 3.1.4.11. Assume marked PLCγ1 remains "
        "membrane-accessible during this pulse and cleaves the BDKRB2 lipid "
        "pool at the PLC-beta unit scale. Buffer water and protons. "
        "Use a hypothetical fourfold maximum ITPKB gain with half response "
        "at 1 U Ca and 1/T maximal conversion at unit ATP and kinase."
    )
    plc: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    dag: Stock = reads_amount(U)
    ip3: Stock = reads_amount(U)
    ip4: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    ca: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    hydrolysis = parameter(1 / (U * T), nonnegative=True)
    basal = parameter(0.25 / (U * U * T), nonnegative=True)
    gain = parameter(3, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    cleave = cycle(
        rate=hydrolysis * plc * lipid,
        per_cycle=[spend(1, lipid), form(1, dag), form(1, ip3)], publish_extent=True,
    )
    charge = cycle(
        rate=basal * kinase * ip3 * atp * (1 + gain * ca / (half + ca)),
        per_cycle=[spend(1, ip3), spend(1, atp), form(1, ip4), form(1, adp)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_itpkb", U)
ip4 = cell.stock(cytosol, "inositol_1345_tetrakisphosphate", U)
response = InositolResponse(plc=phospho_plcg1, lipid=pip2, dag=dag, ip3=ip3, ip4=ip4,
                            kinase=active, ca=calcium, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (
    response,
    synthesis(active, 0.1 * U / T, source="Assume balanced delivery to 1 U active kinase."),
    degradation(active, 0.1 / T, source="Borrow 10 T lifetime from DGKA."),
)
# Initially no product. Count IP3 plus IP4 when following the cleavage pulse.
start: dict[Stock, Quantity] = {active: 1 * U, ip4: 0 * U}


# ITPKB (UniProt P27987, RHEA:11020) supplies the cytosol pool read by InositolResponse.
# Delay cytosolic competence by one effective folding step. Count each completed chain once
# after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "ITPKB", active, route="folding", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
